#!/usr/bin/env bash
# Everyday Google Cloud actions for this project (see docs/cloud.md).
#
#   scripts/gcp.sh status          VM state, disks with monthly cost, bucket size, job disks
#   scripts/gcp.sh start [HOURS] [MACHINE] [GPU]
#                                  start the VM for interactive work as MACHINE (default
#                                  e2-highmem-8), with GPU if given; it stops itself after
#                                  HOURS (default 8)
#   scripts/gcp.sh stop            stop the VM and confirm it is TERMINATED
#   scripts/gcp.sh ssh [cmd]       shell (or one command) on the VM via the IAP tunnel
#   scripts/gcp.sh run [options] -- COMMAND
#                                  run COMMAND unattended on the VM; the VM stops itself
#                                  when it ends, fails or hits --max-hours (see below)
#   scripts/gcp.sh wait JOB        wait for a job's VM to stop, delete its disk, show the result
#   scripts/gcp.sh log JOB         a job's log (bucket copy if finished, live tail if running)
#   scripts/gcp.sh jobs            recent jobs and their exit codes
#   scripts/gcp.sh reap            delete finished jobs' data disks (VM must be stopped)
#   scripts/gcp.sh gcloud ARGS     any gcloud command with the project's config
#
# run options:
#   --machine-type T   VM size for this job (default e2-highmem-8; at most 32 vCPUs in total)
#   --max-hours H      hard maximum runtime (default 4); the VM powers off after it
#   --disk-gb N        new data disk of N GB for this job, mounted at /mnt/data ($BINNER_DATA)
#   --disk-type T      pd-standard (default on the cpu VM, $0.04/GB-month), pd-balanced (faster,
#                      $0.10; default and minimum on the c3d VM) or pd-ssd (fastest, $0.17; the
#                      region's SSD quota of 812 GB covers both)
#   --gpu TYPE         attach one GPU for this job (nvidia-tesla-t4; needs an n1-* machine type;
#                      the next job without --gpu removes it again)
#   --spot             run as a Spot VM: about 40% cheaper, but Google may stop it at any time;
#                      'wait' then says the job was preempted, and it must run again
#   --keep-disk        keep that disk after the job (default: deleted by wait, reap or the next run)
#   --label NAME       short name in the job id (default: job)
#   --commit SHA       repo commit to run (default: HEAD; it must be pushed to origin)
#   --wait             block until the job ends, then clean up and print the result
#
# Two VMs (docs/cloud.md): BINNER_VM=cpu (default) is dl-binner-cpu (N1/N2/E2/C2D machine
# types, GPUs, pd-standard boot disk); BINNER_VM=c3d is dl-binner-c3d (C3D machine types,
# about 2.7 times cheaper per vCPU as Spot; gVNIC and a pd-balanced boot disk; no
# pd-standard job disks, no GPUs). Every command acts on the chosen VM.
#
# The gcloud SDK and the owner's private login live outside the repository in
# $BINNER_GCP_HOME (default ~/.config/binner-gcp). Nothing secret is stored here.
set -euo pipefail

GCP_HOME="${BINNER_GCP_HOME:-$HOME/.config/binner-gcp}"
PROJECT="project-d17bd588-df31-488f-b16"
ZONE="us-central1-a"
BUCKET="gs://dl-binner-archive-167650584170"
case "${BINNER_VM:-cpu}" in
  cpu) VM="dl-binner-cpu"; SSH_ALIAS="dl-binner-gcp"; DEFAULT_MACHINE="e2-highmem-8"
       DEFAULT_DISK="pd-standard"; MACHINES="n1-* n2-* n2d-* e2-* c2d-* t2d-*" ;;
  c3d) VM="dl-binner-c3d"; SSH_ALIAS="dl-binner-c3d"; DEFAULT_MACHINE="c3d-standard-4"
       DEFAULT_DISK="pd-balanced"; MACHINES="c3d-*"
       # Moved from us-central1-a on 2026-12-16: Spot C3D there was reclaimed every 25-30 min
       # (E066). The copy was made from machine image dl-binner-c3d-image; the old VM is
       # stopped in us-central1-a. The ssh alias's IAP tunnel names the same zone.
       ZONE="${BINNER_C3D_ZONE:-us-central1-f}" ;;
  *) echo "error: BINNER_VM must be cpu or c3d" >&2; exit 1 ;;
esac
DATA_DEVICE="binner-data"
REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"

# gcloud verifies downloads by CRC32C. Its fast helper, gcloud-crc32c, is an unsigned binary
# that macOS blocks: a "Not Opened" dialog on each call, then a failed download of any
# object that has only a CRC32C. So the helper is off, and gcloud runs on a Python with
# google-crc32c's C library (a small pixi environment, cached after the first use).
PIXI="${PIXI:-$(command -v pixi || echo /opt/miniconda3/envs/pixi/bin/pixi)}"
CRC_PYTHON="$("$PIXI" exec -s python=3.12 -s google-crc32c -- \
  python -c 'import sys; print(sys.executable)' 2> /dev/null || true)"

g() {
  CLOUDSDK_PYTHON="${CLOUDSDK_PYTHON:-${CRC_PYTHON:-/opt/miniconda3/bin/python3}}" \
  CLOUDSDK_PYTHON_SITEPACKAGES="${CRC_PYTHON:+1}" \
  CLOUDSDK_STORAGE_USE_GCLOUD_CRC32C=false \
  CLOUDSDK_CONFIG="$GCP_HOME/private-gcloud-config" \
  CLOUDSDK_CORE_PROJECT="$PROJECT" \
  CLOUDSDK_CORE_DISABLE_USAGE_REPORTING=true \
    "$GCP_HOME/tools/google-cloud-sdk/bin/gcloud" "$@"
}

die() { echo "error: $*" >&2; exit 1; }
vm_status() { g compute instances describe "$VM" --zone "$ZONE" --format="value(status)"; }
vm_machine() { g compute instances describe "$VM" --zone "$ZONE" --format="value(machineType.basename())"; }
vm_gpu() { g compute instances describe "$VM" --zone "$ZONE" --format="value(guestAccelerators[0].acceleratorType.basename())"; }

# Job data disks carry the label binner-job=<job id>; keep=true protects one.
job_disks() {
  g compute disks list --filter="zone:($ZONE) AND labels.binner-job:*" \
    --format="csv[no-heading](name,sizeGb,labels.keep,users.basename())" 2>/dev/null
}

reap() {
  local status name size keep users
  status="$(vm_status)"
  while IFS=, read -r name size keep users; do
    [ -n "$name" ] || continue
    if [ "$keep" = "true" ]; then
      echo "keeping job disk $name ($size GB, --keep-disk); delete it yourself when done"
      continue
    fi
    if [ -n "$users" ] && [ "$users" != "$VM" ]; then
      echo "job disk $name is attached to $users, not $VM; not deleting it now"
      continue
    fi
    if [ -n "$users" ] && [ "$status" != "TERMINATED" ]; then
      echo "job disk $name is attached and the VM is $status; not deleting it now"
      continue
    fi
    [ -z "$users" ] || g compute instances detach-disk "$VM" --zone "$ZONE" --disk "$name" --quiet
    g compute disks delete "$name" --zone "$ZONE" --quiet
    echo "deleted job disk $name ($size GB)"
  done < <(job_disks)
}

status() {
  echo "== VM"
  g compute instances list --format="table(name,zone.basename(),machineType.basename(),scheduling.provisioningModel:label=MODEL,status,scheduling.maxRunDuration.seconds:label=MAX_RUN_S)"
  echo "== Disks (list price per month: pd-standard \$0.04/GB, pd-balanced \$0.10/GB, pd-ssd \$0.17/GB)"
  g compute disks list --format="csv[no-heading](name,sizeGb,type.basename(),users.basename())" |
    awk -F, 'BEGIN{p["pd-standard"]=0.04;p["pd-balanced"]=0.10;p["pd-ssd"]=0.17}
      {c=$2*p[$3]; t+=c; printf "  %-30s %5s GB  %-12s $%6.2f/month  %s\n",$1,$2,$3,c,$4}
      END{printf "  total disks: $%.2f/month ($%.2f/day)\n",t,t/30}'
  if [ -n "$(job_disks)" ]; then
    echo "  job disks exist; 'scripts/gcp.sh reap' deletes finished ones"
  fi
  echo "== Bucket"
  g storage du -s "$BUCKET" | awk '{printf "  %s  %.1f GB (~$%.2f/month)\n",$2,$1/1e9,$1/1e9*0.02}'
  echo "Credits: Cloud console -> Billing -> Credits (expire 2027-01-12)."
}

# Detach the GPU. gcloud cannot set zero accelerators, but the Compute API accepts an
# empty list; the call uses gcloud's own login token, which is never printed.
remove_gpu() {
  local token i
  token="$(g auth print-access-token)"
  curl -fsS -X POST -H "Authorization: Bearer $token" -H "Content-Type: application/json" \
    -d '{"guestAccelerators": []}' \
    "https://compute.googleapis.com/compute/v1/projects/$PROJECT/zones/$ZONE/instances/$VM/setMachineResources" \
    >/dev/null
  for i in $(seq 30); do
    [ -z "$(vm_gpu)" ] && return 0
    sleep 2
  done
  die "the GPU is still attached after 60 s"
}

# Set machine type, GPU, provisioning model and platform runtime limit; the VM must be
# stopped. A GPU or Spot VM needs maintenance policy TERMINATE (no live migration), and
# a Spot VM no automatic restart; jobs never use automatic restart, since a restarted VM
# would not resume its job.
prepare_vm() {
  local machine="$1" minutes="$2" gpu="${3:-}" spot="${4:-0}" current policy=MIGRATE model=STANDARD
  [ -z "$gpu" ] || [[ "$machine" == n1-* ]] || die "--gpu needs an n1-* machine type, not $machine"
  local pattern ok=0
  for pattern in $MACHINES; do [[ "$machine" == $pattern ]] && ok=1; done
  [ "$ok" = 1 ] || die "$VM takes machine types $MACHINES, not $machine (BINNER_VM chooses the VM)"
  current="$(vm_gpu)"
  if [ -n "$current" ] && [ "$current" != "$gpu" ]; then
    echo "removing GPU $current"
    remove_gpu
  fi
  if [ "$(vm_machine)" != "$machine" ]; then
    echo "setting machine type $machine"
    g compute instances set-machine-type "$VM" --zone "$ZONE" --machine-type "$machine" --quiet
  fi
  local preempt=--no-preemptible  # the API wants the old flag to agree with the model
  [ "$spot" = 1 ] && model=SPOT && preempt=--preemptible
  [ -z "$gpu" ] && [ "$model" = STANDARD ] || policy=TERMINATE
  g compute instances set-scheduling "$VM" --zone "$ZONE" --maintenance-policy="$policy" \
    --provisioning-model="$model" "$preempt" --no-restart-on-failure \
    --max-run-duration="${minutes}m" --instance-termination-action=STOP --quiet
  if [ -n "$gpu" ] && [ "$current" != "$gpu" ]; then
    echo "attaching GPU $gpu"
    g compute instances set-machine-resources "$VM" --zone "$ZONE" \
      --accelerator-type "$gpu" --accelerator-count 1 --quiet
  fi
}

wait_ssh() {
  local i
  for i in $(seq 24); do
    if ssh -o ConnectTimeout=20 "$SSH_ALIAS" true 2>/dev/null; then return 0; fi
    sleep 10
  done
  return 1
}

start() {
  local hours="${1:-8}" machine="${2:-$DEFAULT_MACHINE}" gpu="${3:-}"
  [[ "$hours" =~ ^[0-9]+$ ]] || die "HOURS must be a whole number"
  [ "$(vm_status)" = "TERMINATED" ] || die "the VM is not stopped"
  prepare_vm "$machine" "$((hours * 60))" "$gpu"
  g compute instances start "$VM" --zone "$ZONE"
  echo "VM started as $machine${gpu:+ with $gpu}; it stops itself after $hours h. Stop it sooner with: scripts/gcp.sh stop"
}

run() {
  local machine="$DEFAULT_MACHINE" hours=4 disk_gb=0 disk_type="$DEFAULT_DISK" keep=false label=job commit="" wait=0 gpu="" spot=0
  while [ $# -gt 0 ]; do
    case "$1" in
      --machine-type) machine="$2"; shift 2 ;;
      --max-hours) hours="$2"; shift 2 ;;
      --disk-gb) disk_gb="$2"; shift 2 ;;
      --disk-type) disk_type="$2"; shift 2 ;;
      --gpu) gpu="$2"; shift 2 ;;
      --spot) spot=1; shift ;;
      --keep-disk) keep=true; shift ;;
      --label) label="$2"; shift 2 ;;
      --commit) commit="$2"; shift 2 ;;
      --wait) wait=1; shift ;;
      --) shift; break ;;
      *) die "unknown run option $1 (put the command after --)" ;;
    esac
  done
  [ $# -gt 0 ] || die "no command given (scripts/gcp.sh run [options] -- COMMAND)"
  local command="$*"
  [[ "$hours" =~ ^[0-9]+([.][0-9]+)?$ ]] || die "--max-hours must be a number"
  [[ "$disk_gb" =~ ^[0-9]+$ ]] || die "--disk-gb must be a whole number"
  case "$disk_type" in pd-standard|pd-balanced|pd-ssd) ;; *) die "--disk-type must be pd-standard, pd-balanced or pd-ssd" ;; esac
  [ "$disk_type" != pd-standard ] || [ "$DEFAULT_DISK" = pd-standard ] ||
    die "$VM cannot use pd-standard disks; use pd-balanced or pd-ssd"
  local minutes
  minutes="$(awk -v h="$hours" 'BEGIN{m=int(h*60+0.5); print (m<5?5:m)}')"

  # The commit must be on GitHub, because the VM clones from there.
  git -C "$REPO_ROOT" fetch --quiet origin
  commit="$(git -C "$REPO_ROOT" rev-parse "${commit:-HEAD}")"
  [ -n "$(git -C "$REPO_ROOT" branch -r --contains "$commit" 2>/dev/null)" ] ||
    die "commit ${commit:0:7} is not pushed to origin; push it first"

  [ "$(vm_status)" = "TERMINATED" ] || die "the VM is $(vm_status); one job at a time (stop it or wait)"
  reap

  label="$(printf '%s' "$label" | tr 'A-Z_' 'a-z-' | tr -cd 'a-z0-9-' | cut -c1-30)"
  local job_id disk=""
  job_id="$(date -u +%Y%m%dt%H%M%Sz)-${label:-job}"
  echo "job $job_id: commit ${commit:0:7}, $machine${gpu:+ + $gpu}$([ "$spot" = 1 ] && echo ' (Spot)'), at most $hours h, data disk ${disk_gb} GB $disk_type"

  prepare_vm "$machine" "$((minutes + 15))" "$gpu" "$spot"
  if [ "$disk_gb" -gt 0 ]; then
    disk="job-$job_id"
    g compute disks create "$disk" --zone "$ZONE" --size "${disk_gb}GB" --type "$disk_type" \
      --labels "binner-job=$job_id,keep=$keep" --quiet >/dev/null
    g compute instances attach-disk "$VM" --zone "$ZONE" --disk "$disk" --device-name "$DATA_DEVICE" --quiet
  fi

  # From here on, any failure stops the VM again and removes the new disk.
  LAUNCHED=0
  cleanup_on_failure() {
    if [ "$LAUNCHED" != 1 ]; then
      echo "launch failed; stopping the VM and removing the job disk" >&2
      g compute instances stop "$VM" --zone "$ZONE" --quiet >/dev/null 2>&1 || true
      reap || true
    fi
  }
  trap cleanup_on_failure EXIT

  g compute instances start "$VM" --zone "$ZONE" --quiet >/dev/null
  wait_ssh || die "no SSH to the VM after 4 minutes"
  local user remote="/var/tmp/binner-jobs/$job_id"
  user="$(ssh "$SSH_ALIAS" 'id -un')"
  {
    printf 'JOB_ID=%q\nJOB_USER=%q\nREPO_URL=%q\nCOMMIT=%q\n' "$job_id" "$user" \
      "$(git -C "$REPO_ROOT" remote get-url origin)" "$commit"
    printf 'COMMAND_B64=%q\nBUCKET=%q\nMAX_MINUTES=%q\nDATA_DEVICE=%q\n' \
      "$(printf '%s' "$command" | base64 | tr -d '\n')" "$BUCKET" "$minutes" "${disk:+$DATA_DEVICE}"
  } | ssh "$SSH_ALIAS" "sudo mkdir -p $remote && sudo tee $remote/job.env >/dev/null"
  ssh "$SSH_ALIAS" "sudo tee $remote/vm-job.sh >/dev/null" <"$REPO_ROOT/scripts/vm-job.sh"
  ssh "$SSH_ALIAS" "sudo systemd-run --quiet --unit=binner-job-$job_id --collect \
    --property=After=network-online.target --property=Wants=network-online.target \
    --property=TimeoutStopSec=180 /bin/bash $remote/vm-job.sh $remote/job.env"
  LAUNCHED=1
  trap - EXIT
  echo "job $job_id is running. Follow it with: scripts/gcp.sh log $job_id"
  echo "When it ends the VM powers off; 'scripts/gcp.sh wait $job_id' cleans up and shows the result."
  [ "$wait" = 1 ] && wait_job "$job_id"
  return 0
}

wait_job() {
  local job="$1" s
  while true; do
    # A failed query (network trouble on this side) is retried, not fatal.
    s="$(vm_status 2>/dev/null)" || s="unknown"
    case "$s" in TERMINATED|STOPPED|SUSPENDED) break ;; esac
    sleep 60
  done
  echo "VM is $s"
  reap
  show_log "$job" | tail -n 25
  g storage cat "$BUCKET/binner/jobs/$job/status.json" 2>/dev/null || echo "(no status.json in the bucket)"
  preempted_since "$job"
}

# Say so if Google preempted the (Spot) VM after the job started. The job id begins
# with its UTC start time, for example 20261202t101500z-label.
preempted_since() {
  local t="${1%%-*}" when
  t="${t:0:4}-${t:4:2}-${t:6:2}T${t:9:2}:${t:11:2}:${t:13:2}Z"
  when="$(g compute operations list --zones "$ZONE" \
    --filter="operationType=compute.instances.preempted AND targetLink~/$VM\$ AND insertTime>=$t" \
    --format="value(insertTime)" 2>/dev/null | head -n 1)"
  [ -z "$when" ] || echo "PREEMPTED: Google stopped the Spot VM at $when; the job did not finish. Run it again."
}

show_log() {
  local job="$1"
  if g storage ls "$BUCKET/binner/jobs/$job/job.log" >/dev/null 2>&1; then
    g storage cat "$BUCKET/binner/jobs/$job/job.log"
  elif [ "$(vm_status)" = "RUNNING" ]; then
    ssh "$SSH_ALIAS" "sudo tail -n 60 /var/tmp/binner-jobs/$job/job.log"
  else
    echo "no log for $job in the bucket, and the VM is not running"
  fi
}

list_jobs() {
  local dir
  for dir in $(g storage ls "$BUCKET/binner/jobs/" 2>/dev/null | tail -n 15); do
    g storage cat "${dir}status.json" 2>/dev/null | tr -d '\n' | sed 's/  */ /g'
    echo
  done
}

case "${1:-}" in
  status) status ;;
  start) shift; start "$@" ;;
  stop)
    g compute instances stop "$VM" --zone "$ZONE"
    vm_status ;;
  ssh) shift; ssh "$SSH_ALIAS" "$@" ;;
  run) shift; run "$@" ;;
  wait) [ -n "${2:-}" ] || die "usage: scripts/gcp.sh wait JOB"; wait_job "$2" ;;
  log) [ -n "${2:-}" ] || die "usage: scripts/gcp.sh log JOB"; show_log "$2" ;;
  jobs) list_jobs ;;
  reap) reap ;;
  gcloud) shift; g "$@" ;;
  *) sed -n '2,39p' "$0"; exit 2 ;;
esac
