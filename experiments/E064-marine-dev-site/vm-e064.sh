#!/usr/bin/env bash
# E064 on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): CAMI II marine as a dev site.
#
# Usage: bash vm-e064.sh prep
#
# prep (job A; c3d-standard-8, 150 GB pd-balanced): `binbench prepare --site marine --upload
#   --mirror-reads` downloads CAMI's PUBLISSO tarballs four at a time, checks each against
#   CAMI's md5sums.txt while extracting, writes the multi-split dataset (contigs.fna.gz,
#   truth.tsv, prepare.json, setup/, mappings/) to binner/datasets/cami2-marine/ and
#   mirrors every sample's reads to binner/reads/marine/S<n>.fq.gz with a record.
#   Resumable: a dataset or read record already in the bucket is not made again.
set -uo pipefail
MODE="${1:?usage: vm-e064.sh prep}"
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E064"
mkdir -p "$D/logs"
stamp() { date -u +%FT%TZ; }
upload_logs() {
  for f in "$D"/logs/*.log; do
    [ -e "$f" ] || continue
    gcloud storage cp "$f" "$OUT/logs/$(basename "$f" .log)-$BINNER_JOB_ID.log" > /dev/null 2>&1
  done
}
fail() { echo "FAIL: $1"; upload_logs; exit "$2"; }

nproc; free -g; df -h "$D"
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!

case "$MODE" in
  prep)
    pixi install --frozen -e prep > /dev/null || fail "pixi install prep" 2
    echo "[$(stamp)] prepare marine"
    pixi run -e prep binbench prepare --site marine --upload --mirror-reads \
      --parallel-samples 4 --threads "$(nproc)" 2>&1 | tee "$D/logs/prepare.log"
    rc=${PIPESTATUS[0]}
    [ "$rc" = 0 ] || fail "prepare (exit $rc)" 3
    [ -s "$D/cami2-marine/prepare.json" ] && python3 -c '
import json, sys
r = json.load(open(sys.argv[1]))
print({k: r[k] for k in ("contigs", "bp", "genomes", "depth_samples")})
for row in r["timings"]:
    print(row)
' "$D/cami2-marine/prepare.json"
    gcloud storage ls -l "$B/binner/reads/marine/" | tail -n 25
    ;;
  *) fail "unknown mode $MODE" 2 ;;
esac
kill "$SAMPLER"
upload_logs
echo "== exit 0"
