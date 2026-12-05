#!/usr/bin/env bash
# E055 on the VM (scripts/gcp.sh run --spot, n2-standard-32, 800 GB pd-ssd job disk):
# Metabuli 1.2.0 classifies Skin's eligible contigs against GTDB R226 species
# representatives (`gtdb226`, the owner's choice). No truth is read here.
#
# 1. Skin's contigs from the bucket; the eligible ones (>= 1 kb, v0's floor) to a FASTA.
# 2. The database, streamed from Metabuli's public S3 store onto the job disk:
#    s5cmd (16 parallel parts, in order) -> pigz -> tar; fallback a single curl stream.
#    It lives only on the job disk, which is deleted after the job; it never goes to
#    the bucket.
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
URL_S3="s3://steineggerlab/metabuli/gtdb226.tar.gz"
URL_HTTP="https://opendata.mmseqs.org/metabuli/gtdb226.tar.gz"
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

echo "[$(stamp)] database download and unpacking"
t0=$(date +%s)
AWS_REGION=us-east-1 timeout 120m "$MB/s5cmd" --no-sign-request cat --concurrency 16 \
  --part-size 64 "$URL_S3" 2> "$D/logs/download.log" \
  | timeout 120m "$MB/pigz" -dc 2>> "$D/logs/download.log" \
  | timeout 120m tar -xf - -C "$D/db" 2>> "$D/logs/download.log"
rc=$?
echo "s5cmd stream exit $rc after $(( $(date +%s) - t0 )) s"
if [ "$rc" != 0 ]; then
  rm -rf "$D/db" && mkdir -p "$D/db"
  t0=$(date +%s)
  T="$(( $(left) - 60 ))m"  # keep an hour for the classification
  timeout "$T" curl -sSfL --retry 5 "$URL_HTTP" 2>> "$D/logs/download.log" \
    | timeout "$T" "$MB/pigz" -dc 2>> "$D/logs/download.log" \
    | timeout "$T" tar -xf - -C "$D/db" 2>> "$D/logs/download.log"
  rc=$?
  echo "curl stream exit $rc after $(( $(date +%s) - t0 )) s"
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
