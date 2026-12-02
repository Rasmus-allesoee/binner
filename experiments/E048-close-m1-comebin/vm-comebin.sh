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

# 1. NVIDIA driver. `ubuntu-drivers install --gpgpu` installs the recommended headless
# server driver, and that recommendation changed between two runs on 2026-12-02
# (595, then 620), leaving the 595 kernel module loaded under 620 libraries. So the
# kernel module and nvidia-smi are pinned to the highest installed user-space
# version, and the module is reloaded, which avoids a reboot.
installed() { dpkg-query -W -f='${db:Status-Abbrev}' "$1" 2>/dev/null | grep -q '^ii'; }
show_driver() {
  dpkg-query -W -f='${db:Status-Abbrev} ${Package} ${Version}\n' '*nvidia*' 2>/dev/null | grep '^ii'
  echo "module on disk: $(modinfo -F version nvidia 2>/dev/null)"
  cat /proc/driver/nvidia/version 2>/dev/null
}
if ! nvidia-smi >/dev/null 2>&1; then
  stamp "setting up the NVIDIA driver"
  export DEBIAN_FRONTEND=noninteractive
  sudo -E apt-get update -q || exit 40
  if ! dpkg-query -W -f='${db:Status-Abbrev}\n' 'nvidia-headless-no-dkms-*' 2>/dev/null | grep -q '^ii'; then
    command -v ubuntu-drivers >/dev/null || sudo -E apt-get install -y -q ubuntu-drivers-common || exit 40
    sudo ubuntu-drivers list --gpgpu
    sudo -E ubuntu-drivers install --gpgpu || exit 40
  fi
  ver="$(dpkg-query -W -f='${db:Status-Abbrev} ${Package}\n' 'nvidia-headless-no-dkms-*' 2>/dev/null |
    awk '$1 == "ii" {print $2}' | sed -n 's/^nvidia-headless-no-dkms-\([0-9]*\)-server.*$/\1/p' |
    sort -n | tail -n 1)"
  [ -n "$ver" ] || { show_driver; exit 40; }
  flavour=""; installed "nvidia-headless-no-dkms-$ver-server-open" && flavour="-open"
  # nvidia-smi is in nvidia-utils-<version>-server, shared by the open and closed variants.
  sudo -E apt-get install -y -q "nvidia-utils-$ver-server" \
    "linux-modules-nvidia-$ver-server$flavour-$(uname -r)" || { show_driver; exit 40; }
  sudo -E apt-get install -y -q nvidia-modprobe || true
  sudo modprobe -r nvidia_uvm nvidia_drm nvidia_modeset nvidia 2>/dev/null || true
  sudo modprobe nvidia || true
  nvidia-smi || { show_driver; exit 41; }
fi
# CUDA also needs the UVM module and its device node, which only root can create.
sudo modprobe nvidia_uvm || true
command -v nvidia-modprobe >/dev/null && sudo nvidia-modprobe -u -c=0
sudo nvidia-smi >/dev/null
show_driver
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
