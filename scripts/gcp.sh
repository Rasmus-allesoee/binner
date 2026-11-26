#!/usr/bin/env bash
# Everyday Google Cloud actions for this project (see docs/cloud.md).
#
#   scripts/gcp.sh status        VM state, disks with monthly cost, bucket size
#   scripts/gcp.sh start         start the VM (remember to stop it)
#   scripts/gcp.sh stop          stop the VM and confirm it is TERMINATED
#   scripts/gcp.sh ssh [cmd]     shell (or one command) on the VM via the IAP tunnel
#   scripts/gcp.sh gcloud ARGS   any gcloud command with the project's config
#
# The gcloud SDK and the owner's private login live outside the repository in
# $BINNER_GCP_HOME (default ~/.config/binner-gcp). Nothing secret is stored here.
set -euo pipefail

GCP_HOME="${BINNER_GCP_HOME:-$HOME/.config/binner-gcp}"
PROJECT="project-d17bd588-df31-488f-b16"
ZONE="us-central1-a"
VM="dl-binner-cpu"
BUCKET="gs://dl-binner-archive-167650584170"
SSH_ALIAS="dl-binner-gcp"

g() {
  CLOUDSDK_PYTHON="${CLOUDSDK_PYTHON:-/opt/miniconda3/bin/python3}" \
  CLOUDSDK_CONFIG="$GCP_HOME/private-gcloud-config" \
  CLOUDSDK_CORE_PROJECT="$PROJECT" \
  CLOUDSDK_CORE_DISABLE_USAGE_REPORTING=true \
    "$GCP_HOME/tools/google-cloud-sdk/bin/gcloud" "$@"
}

status() {
  echo "== VM"
  g compute instances list --format="table(name,zone.basename(),machineType.basename(),status)"
  echo "== Disks (list price per month: pd-standard \$0.04/GB, pd-balanced \$0.10/GB, pd-ssd \$0.17/GB)"
  g compute disks list --format="csv[no-heading](name,sizeGb,type.basename(),users.basename())" |
    awk -F, 'BEGIN{p["pd-standard"]=0.04;p["pd-balanced"]=0.10;p["pd-ssd"]=0.17}
      {c=$2*p[$3]; t+=c; printf "  %-24s %5s GB  %-12s $%6.2f/month  %s\n",$1,$2,$3,c,$4}
      END{printf "  total disks: $%.2f/month ($%.2f/day)\n",t,t/30}'
  echo "== Bucket"
  g storage du -s "$BUCKET" | awk '{printf "  %s  %.1f GB (~$%.2f/month)\n",$2,$1/1e9,$1/1e9*0.02}'
  echo "Credits: Cloud console -> Billing -> Credits (expire 2027-01-12)."
}

case "${1:-}" in
  status) status ;;
  start)
    g compute instances start "$VM" --zone "$ZONE"
    echo "VM started. Stop it with: scripts/gcp.sh stop" ;;
  stop)
    g compute instances stop "$VM" --zone "$ZONE"
    g compute instances describe "$VM" --zone "$ZONE" --format="value(status)" ;;
  ssh) shift; ssh "$SSH_ALIAS" "$@" ;;
  gcloud) shift; g "$@" ;;
  *) sed -n '2,11p' "$0"; exit 2 ;;
esac
