#!/usr/bin/env bash
# E055 on the VM (scripts/gcp.sh run --spot, n2-standard-32, 800 GB pd-ssd job disk):
# Metabuli 1.2.0 classifies Skin's eligible contigs against GTDB R226 species
# representatives (`gtdb226`, the owner's choice). No truth is read here.
#
# 1. Skin's contigs from the bucket; the eligible ones (>= 1 kb, v0's floor) to a FASTA.
# 2. The database from Metabuli's public S3 store onto the job disk: aria2c (parallel
#    parts) to a file, then rapidgzip -> tar (the archive is deleted after unpacking). It
#    lives only on the job disk, which is deleted after the job; it never goes to the
#    bucket.
# 3. metabuli classify --seq-mode 3 --lineage 1 (defaults otherwise).
# 4. The classification (gzipped) and report go to
#    $BINNER_BUCKET/binner/datasets/cami2-skin/taxonomy/, the logs to binner/runs/E055/.
# A progress line (memory, database size on disk) goes to the job log every 60 s.
# The tools run straight from the environment's bin folder under `timeout`, so a hang
# ends at its timeout (pixi would not pass the signal on to them).
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E055"
TAX="$B/binner/datasets/cami2-skin/taxonomy"
# Metabuli's public store (opendata.mmseqs.org/metabuli/ redirects here), by two host names.
URL_S3="https://steineggerlab.s3.amazonaws.com/metabuli/gtdb226.tar.gz"
URL_S3_REGIONAL="https://steineggerlab.s3.us-east-1.amazonaws.com/metabuli/gtdb226.tar.gz"
mkdir -p "$D/logs" "$D/db" "$D/out" "$D/cami2-skin"
START=$(date +%s)
BUDGET_MIN=285  # the job's cap is 5 h (--max-hours 5); stop each step in time to upload logs
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
upload_logs() {
  for f in "$D"/logs/*.log; do
    gcloud storage cp "$f" "$OUT/$(basename "$f" .log)-$BINNER_JOB_ID.log" > /dev/null 2>&1
  done
}

pixi install --frozen -e default || exit 1
pixi install --frozen -e metabuli || exit 1
MB="$PWD/.pixi/envs/metabuli/bin"
"$MB/metabuli" 2>&1 | grep -i "version" | head -2
nproc; free -g; df -h "$D"

( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') db_mb=$(du -sm "$D/db" 2>/dev/null | cut -f1)"
  done ) &
SAMPLER=$!

echo "[$(stamp)] Skin's eligible contigs"
gcloud storage cp "$B/binner/datasets/cami2-skin/contigs.fna.gz" "$D/cami2-skin/" > /dev/null 2>&1 \
  || { echo "fetch contigs failed"; exit 2; }
pixi run python - "$D/cami2-skin/contigs.fna.gz" "$D/skin-eligible.fna" <<'EOF' || exit 3
import sys
from binner.io import read_fasta
n = bp = 0
with open(sys.argv[2], "w") as out:
    for name, seq in read_fasta(sys.argv[1]):
        if len(seq) >= 1000:
            out.write(f">{name}\n{seq}\n")
            n += 1
            bp += len(seq)
print(f"eligible contigs: {n}, {bp / 1e9:.3f} Gbp")
EOF

echo "[$(stamp)] database download"
# aria2c: 32 connections over two host names of the same S3 bucket (16 per host). A single
# connection gets about 30 MB/s; s5cmd's ordered stream stalled at about 1 MB/s (first job).
t0=$(date +%s)
timeout 60m "$MB/aria2c" -x 16 -s 32 -k 64M --file-allocation=falloc --max-tries=10 \
  --retry-wait=10 --summary-interval=60 --console-log-level=warn --auto-file-renaming=false \
  -d "$D" -o gtdb226.tar.gz "$URL_S3" "$URL_S3_REGIONAL" > "$D/logs/download.log" 2>&1
rc=$?
grep -h "DL:\|ERR\|error" "$D/logs/download.log" | tail -n 3
echo "aria2c exit $rc after $(( $(date +%s) - t0 )) s: $(du -sh "$D/gtdb226.tar.gz" | cut -f1)"
if [ "$rc" = 0 ]; then
  echo "[$(stamp)] unpacking"
  t0=$(date +%s)
  # rapidgzip decompresses one gzip stream in parallel; pigz ran at about 120 MB/s
  # (one core) in the second job, which a Spot preemption then ended.
  timeout 60m "$MB/rapidgzip" -d -c -P 32 "$D/gtdb226.tar.gz" 2>> "$D/logs/download.log" \
    | timeout 60m tar -xf - -C "$D/db" 2>> "$D/logs/download.log"
  rc=$?
  echo "unpacking exit $rc after $(( $(date +%s) - t0 )) s"
  rm -f "$D/gtdb226.tar.gz"
fi
[ "$rc" = 0 ] || { upload_logs; exit 4; }
DB="$(dirname "$(find "$D/db" -maxdepth 3 -name db.parameters | head -1)")"
[ -n "$DB" ] && [ -d "$DB" ] || { echo "no db.parameters under $D/db"; find "$D/db" -maxdepth 2 | head; upload_logs; exit 5; }
echo "database at $DB: $(du -sh "$DB" | cut -f1)"; ls -la "$DB"; cat "$DB/db.parameters"
big="$(ls -S "$DB" | head -1)"
echo "read speed check ($big): $(dd if="$DB/$big" of=/dev/null bs=16M count=256 iflag=direct 2>&1 | tail -1)"

echo "[$(stamp)] classification"
t0=$(date +%s)
timeout "$(left)m" "$MB/metabuli" classify --seq-mode 3 --lineage 1 --threads 32 --max-ram 110 \
  "$D/skin-eligible.fna" "$DB" "$D/out" skin > "$D/logs/classify.log" 2>&1
rc=$?
echo "classify exit $rc after $(( $(date +%s) - t0 )) s"
tail -n 25 "$D/logs/classify.log"
kill "$SAMPLER"
if [ "$rc" = 0 ]; then
  gzip -c "$D/out/skin_classifications.tsv" > "$D/out/metabuli-gtdb226-classifications.tsv.gz"
  gcloud storage cp "$D/out/metabuli-gtdb226-classifications.tsv.gz" "$TAX/" > /dev/null 2>&1 || rc=6
  gcloud storage cp "$D/out/skin_report.tsv" "$TAX/metabuli-gtdb226-report.tsv" > /dev/null 2>&1 || rc=6
  cp "$DB/db.parameters" "$D/logs/db-parameters.log"
fi
upload_logs
echo "== exit $rc"
exit "$rc"
