#!/usr/bin/env bash
# One unattended job on the cloud VM. `scripts/gcp.sh run` copies this file and a
# job.env next to it into /var/tmp/binner-jobs/<job id>/ and starts it as root with
# systemd-run, so it survives the SSH session ending. Never run it on the Mac.
#
# What it does, in order:
#   1. schedules a hard power-off after MAX_MINUTES (the guest-side runtime limit;
#      the instance's max-run-duration is the platform-side one);
#   2. holds OS updates for this boot (apt timers and unattended-upgrades masked) and
#      snap refreshes for the job's length, and keeps the job user's systemd manager
#      lingering, so closing an SSH session cannot stop the job's snap commands;
#   3. formats (if new) and mounts the job's data disk at /mnt/data;
#   4. installs the pinned pixi if missing, and checks out the repo at COMMIT;
#   5. runs COMMAND as the job user in the repo, logging to job.log, and stops it
#      a few minutes before MAX_MINUTES so that step 6 still has time to upload;
#   6. always: writes status.json, copies job.log and status.json to
#      $BUCKET/binner/jobs/<job id>/, unmounts the disk and powers the VM off.
# Uploads use curl with the VM's metadata-server token, because the snap-packaged
# gcloud cannot start once a shutdown is under way (seen in the 2026-11-28 test).
#
# Input: job.env (path as $1) defining JOB_ID, JOB_USER, REPO_URL, COMMIT,
# COMMAND_B64, BUCKET, MAX_MINUTES, DATA_DEVICE (empty when there is no disk),
# NO_SHUTDOWN (1 only for local debugging).
set -uo pipefail

ENV_FILE="$1"
# shellcheck source=/dev/null
source "$ENV_FILE"
DIR="$(dirname "$ENV_FILE")"
LOG="$DIR/job.log"
HOME_DIR="$(getent passwd "$JOB_USER" | cut -d: -f6)"
REPO="$HOME_DIR/binner"
PIXI_VERSION=0.85.0
PIXI_SHA256=e3c34f16cb634d5f20ffd4aa60a2844b3cacbdb16b0566c2dfe1d89619f13cab
STARTED="$(date -u +%FT%TZ)"
EXIT_CODE=""
PHASE="setup"

log() { printf '[%s] %s\n' "$(date -u +%FT%TZ)" "$*" >>"$LOG"; }

# upload FILE: create $BUCKET/binner/jobs/<job id>/<file name> through the JSON API.
upload() {
  local token bucket object
  token="$(curl -fs -H 'Metadata-Flavor: Google' \
    http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token |
    sed -n 's/.*"access_token" *: *"\([^"]*\)".*/\1/p')"
  bucket="${BUCKET#gs://}"
  object="binner%2Fjobs%2F$JOB_ID%2F$(basename "$1")"
  [ -n "$token" ] && curl -fsS -X POST --data-binary @"$1" \
    -H "Authorization: Bearer $token" -H "Content-Type: application/octet-stream" \
    "https://storage.googleapis.com/upload/storage/v1/b/$bucket/o?uploadType=media&name=$object" >/dev/null
}

finish() {
  local code=$?
  trap - EXIT TERM INT HUP
  [ -n "$EXIT_CODE" ] || EXIT_CODE="$code"
  log "job ended in phase '$PHASE' with exit code $EXIT_CODE"
  local machine
  machine="$(curl -fs -H 'Metadata-Flavor: Google' \
    http://metadata.google.internal/computeMetadata/v1/instance/machine-type | awk -F/ '{print $NF}')"
  cat >"$DIR/status.json" <<JSON
{"job_id": "$JOB_ID", "commit": "$COMMIT", "machine_type": "$machine",
 "started": "$STARTED", "ended": "$(date -u +%FT%TZ)", "phase": "$PHASE",
 "exit_code": $EXIT_CODE, "max_minutes": $MAX_MINUTES, "data_disk": "${DATA_DEVICE:-}"}
JSON
  upload "$DIR/status.json" >>"$DIR/upload.log" 2>&1 &&
    upload "$LOG" >>"$DIR/upload.log" 2>&1 ||
    log "log upload failed (see upload.log on the VM)"
  if mountpoint -q /mnt/data; then sync; umount /mnt/data || umount -l /mnt/data; fi
  if [ "${NO_SHUTDOWN:-0}" != 1 ]; then shutdown -h now "binner job $JOB_ID finished"; fi
  exit "$EXIT_CODE"
}
on_signal() {
  EXIT_CODE=143
  log "received a stop signal (maximum runtime or shutdown)"
  [ -n "${child:-}" ] && kill -TERM "$child" 2>/dev/null
  exit 143
}
trap finish EXIT
trap on_signal TERM INT HUP

log "job $JOB_ID starting on commit $COMMIT, maximum $MAX_MINUTES minutes"

# 1. Guest-side hard limit: power off even if the command hangs.
if [ "${NO_SHUTDOWN:-0}" != 1 ]; then
  shutdown -h "+$MAX_MINUTES" "binner job $JOB_ID reached its maximum runtime" >>"$LOG" 2>&1
fi

# 2. Hold OS updates for this boot (runtime masks lapse at the next boot).
systemctl stop apt-daily.timer apt-daily-upgrade.timer unattended-upgrades.service >>"$LOG" 2>&1
systemctl mask --runtime apt-daily.timer apt-daily-upgrade.timer \
  apt-daily.service apt-daily-upgrade.service unattended-upgrades.service >>"$LOG" 2>&1
# Snap refreshes restart a snap's running commands (gcloud is a snap): hold them too.
snap refresh --hold="$(( MAX_MINUTES / 60 + 2 ))h" >>"$LOG" 2>&1 || log "could not hold snap refreshes"
log "apt timers, unattended-upgrades and snap refreshes held for this job"
# Keep the job user's systemd manager alive for the job. Without lingering, an SSH session
# (scripts/gcp.sh log or ssh) starts the manager, the job's snap commands (gcloud) run in
# its scopes, and when the last session closes the manager stops and sends them SIGTERM:
# that killed a 5 GB upload mid-way on 2026-12-11 (E064).
loginctl enable-linger "$JOB_USER" >>"$LOG" 2>&1 && log "lingering on for $JOB_USER" ||
  log "could not enable lingering for $JOB_USER"

# 3. Data disk.
if [ -n "${DATA_DEVICE:-}" ]; then
  PHASE="data disk"
  DEV="/dev/disk/by-id/google-$DATA_DEVICE"
  for _ in $(seq 30); do [ -e "$DEV" ] && break; sleep 2; done
  [ -e "$DEV" ] || { log "data disk $DEV not found"; exit 20; }
  if ! blkid "$DEV" >/dev/null 2>&1; then
    log "formatting new data disk $DEV"
    mkfs.ext4 -q -m 0 -E lazy_itable_init=0,lazy_journal_init=0 -F "$DEV" >>"$LOG" 2>&1 || exit 21
  fi
  mkdir -p /mnt/data && mount -o discard,defaults "$DEV" /mnt/data || exit 22
  chown "$JOB_USER": /mnt/data
  log "data disk mounted at /mnt/data ($(df -h /mnt/data | awk 'NR==2{print $2}'))"
fi

as_user() { runuser -u "$JOB_USER" -- env HOME="$HOME_DIR" PATH="$HOME_DIR/.pixi/bin:/snap/bin:/usr/local/bin:/usr/bin:/bin" "$@"; }

# 4. Toolchain and code.
PHASE="checkout"
if [ ! -x "$HOME_DIR/.pixi/bin/pixi" ]; then
  log "installing pixi $PIXI_VERSION"
  tarball="$DIR/pixi.tar.gz"
  curl -fsSL -o "$tarball" \
    "https://github.com/prefix-dev/pixi/releases/download/v$PIXI_VERSION/pixi-x86_64-unknown-linux-musl.tar.gz" || exit 30
  echo "$PIXI_SHA256  $tarball" | sha256sum -c - >>"$LOG" 2>&1 || { log "pixi checksum mismatch"; exit 31; }
  as_user mkdir -p "$HOME_DIR/.pixi/bin"
  tar -xzf "$tarball" -C "$HOME_DIR/.pixi/bin" && chown "$JOB_USER": "$HOME_DIR/.pixi/bin/pixi" || exit 32
fi
if [ ! -d "$REPO/.git" ]; then
  as_user git clone --quiet "$REPO_URL" "$REPO" >>"$LOG" 2>&1 || exit 33
fi
as_user git -C "$REPO" fetch --quiet origin >>"$LOG" 2>&1 || exit 34
as_user git -C "$REPO" checkout --quiet --force --detach "$COMMIT" >>"$LOG" 2>&1 || exit 35
as_user git -C "$REPO" clean -fdq -e .pixi >>"$LOG" 2>&1
log "repo at $(as_user git -C "$REPO" rev-parse --short HEAD)"

# 5. The command.
PHASE="command"
COMMAND="$(printf '%s' "$COMMAND_B64" | base64 -d)"
log "command: $COMMAND"
log "----- command output -----"
cd "$REPO" || exit 36
# Stop the command before the power-off so that the normal ending can upload.
MARGIN=$(( MAX_MINUTES > 30 ? 5 : 3 ))
CMD_MINUTES=$(( MAX_MINUTES - MARGIN > 2 ? MAX_MINUTES - MARGIN : 2 ))
as_user env BINNER_JOB_ID="$JOB_ID" BINNER_JOB_DIR="$DIR" BINNER_BUCKET="$BUCKET" \
  BINNER_DATA="$( [ -n "${DATA_DEVICE:-}" ] && echo /mnt/data )" \
  timeout --signal=TERM --kill-after=60 "${CMD_MINUTES}m" bash -c "$COMMAND" >>"$LOG" 2>&1 &
child=$!
wait "$child"
EXIT_CODE=$?
log "----- end of command output -----"
if [ "$EXIT_CODE" = 124 ] || [ "$EXIT_CODE" = 137 ]; then
  PHASE="time limit"
  log "command stopped at its time limit of $CMD_MINUTES minutes"
  exit "$EXIT_CODE"
fi
PHASE="done"
exit "$EXIT_CODE"
