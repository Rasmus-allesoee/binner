#!/usr/bin/env bash
# E048 on the VM (scripts/gcp.sh run --gpu nvidia-tesla-t4 --machine-type
# n1-standard-16): COMEBin on multi-split Oral with contigs >= 2 kb.
#   1. Install the NVIDIA driver once (Ubuntu's own packages, via ubuntu-drivers),
#      unless nvidia-smi already works; it stays on the boot disk.
#   2. Fetch the Oral dataset (contigs, depth, 10 BAMs, split depth) from the bucket.
#   3. Install the default and comebin pixi environments and check that PyTorch
#      sees the GPU.
#   4. binbench baseline --tool comebin --min-contig 2000 --device cuda --upload.
# Scoring happens on the Mac (binbench eval). Exit codes 40-45 name the step that failed.
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
mkdir -p "$D/logs"
stamp() { echo "[$(date -u +%FT%TZ)] $*"; }

if ! nvidia-smi >/dev/null 2>&1; then
  stamp "installing the NVIDIA driver"
  export DEBIAN_FRONTEND=noninteractive
  sudo -E apt-get update -q || exit 40
  command -v ubuntu-drivers >/dev/null || sudo -E apt-get install -y -q ubuntu-drivers-common || exit 40
  sudo ubuntu-drivers list --gpgpu
  sudo -E ubuntu-drivers install --gpgpu || exit 40
  # --gpgpu installs the headless driver (on 2026-12-02 the "open" kernel modules:
  # nvidia-headless-no-dkms-595-server-open); nvidia-smi comes with the matching
  # nvidia-utils-<version>-server, shared by the open and closed variants.
  ver="$(dpkg-query -W -f='${Package}\n' 'nvidia-headless-no-dkms-*' 2>/dev/null |
    sed -n 's/^nvidia-headless-no-dkms-\([0-9]*\)-server.*$/\1/p' | sort -n | tail -n 1)"
  [ -n "$ver" ] || exit 40
  sudo -E apt-get install -y -q "nvidia-utils-$ver-server" || exit 40
  sudo modprobe nvidia || true
  nvidia-smi || exit 41
fi
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv

stamp "fetching cami2-oral"
gcloud storage cp -r "$B/binner/datasets/cami2-oral" "$D/" > "$D/logs/fetch.log" 2>&1 || exit 42
du -sh "$D/cami2-oral"

pixi install --frozen -e default && pixi install --frozen -e comebin || exit 43
pixi run --frozen -e comebin python -c \
  "import torch; assert torch.cuda.is_available(); print(torch.__version__, torch.cuda.get_device_name(0))" || exit 44
df -h / "$D"

stamp "COMEBin starts"
pixi run binbench baseline --tool comebin --dataset cami2-oral \
  --out "$D/out/cami2-oral/comebin-min2000" --threads 16 --device cuda --min-contig 2000 --upload
rc=$?
stamp "COMEBin ended with exit code $rc"
tail -n 40 "$D/out/cami2-oral/comebin-min2000/tool.log"
exit "$rc"
