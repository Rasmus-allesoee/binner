#!/usr/bin/env bash
# E056 on the VM (scripts/gcp.sh run --spot, n2-highmem-32 or n2-standard-32, 800 GB pd-ssd
# job disk): Metabuli 1.2.0 classifies Gastrointestinal's and Oral's eligible contigs
# against GTDB R226 species representatives (`gtdb226`, as E055), then `binbench run` runs
# v0's taxonomy mode (configs/e055-taxonomy.yaml) on both sites (label E056-taxa).
#
# Usage: bash vm-e056.sh [BUDGET_MIN]   (default 225: the job's cap is 4 h; 285 for 5 h)
#
# Per site, in order Gastrointestinal, Oral:
# 1. The classification: from the bucket if an earlier attempt finished it, else Metabuli
#    on the eligible contigs (>= 1 kb, v0's floor). The database (aria2c, then rapidgzip ->
#    tar, as vm-e055.sh) is fetched once, only if a site still needs it; it lives only on
#    the job disk, which is deleted after the job, never in the bucket.
#    `--match-per-kmer 8` from the start (Metabuli raised it to 8 on Skin's first chunk),
#    `--max-ram` 87% of the VM's memory (Skin peaked at 123 of 128 GB with 110 GiB).
#    The classification and report go to $BINNER_BUCKET/binner/datasets/<site>/taxonomy/
#    as soon as they exist.
# 2. The taxa file (`binner taxa --metabuli`) to the same folder; its sha256 to the log.
# 3. `binbench run` as vm-e053.sh: the run goes to $BINNER_BUCKET/binner/runs/E056/<site>/
#    with its log and exit code, its run folder and, last, its run-log line (run.jsonl,
#    the done mark); a site whose run.jsonl exists is skipped.
# So a rerun after a Spot preemption repeats only what is missing. No truth is read
# except by the harness's scoring. Logs go to binner/runs/E056/.
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E056"
SITES="cami2-gastrointestinal cami2-oral"
CLS=metabuli-gtdb226-classifications.tsv.gz
REPORT=metabuli-gtdb226-report.tsv
TAXA=metabuli-gtdb226-taxa.tsv.gz
URL_S3="https://steineggerlab.s3.amazonaws.com/metabuli/gtdb226.tar.gz"
URL_S3_REGIONAL="https://steineggerlab.s3.us-east-1.amazonaws.com/metabuli/gtdb226.tar.gz"
RUN_RESERVE_MIN=45  # left for the two binbench runs when Metabuli's timeout is set
export BINNER_RESULTS="$D/results" BINNER_RUNS="$D/runs"
mkdir -p "$D/logs" "$D/db" "$D/out" "$BINNER_RESULTS" "$BINNER_RUNS/cache"
START=$(date +%s)
BUDGET_MIN="${1:-225}"
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
upload_logs() {
  for f in "$D"/logs/*.log; do
    gcloud storage cp "$f" "$OUT/$(basename "$f" .log)-$BINNER_JOB_ID.log" > /dev/null 2>&1
  done
}
fail() { echo "FAIL: $1"; upload_logs; exit "$2"; }

pixi install --frozen -e default || exit 1
pixi install --frozen -e metabuli || exit 1
MB="$PWD/.pixi/envs/metabuli/bin"
"$MB/metabuli" 2>&1 | grep -i "version" | head -2
nproc; free -g; df -h "$D"
MEM_GIB=$(free -g | awk 'NR==2 {print $2}')
MAXRAM=$(( MEM_GIB * 87 / 100 ))
echo "budget $BUDGET_MIN min; memory $MEM_GIB GiB; Metabuli --max-ram $MAXRAM"

( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') db_mb=$(du -sm "$D/db" 2>/dev/null | cut -f1)"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!

echo "[$(stamp)] inputs"
NEED=""
for ds in $SITES; do
  mkdir -p "$D/$ds/taxonomy"
  for f in contigs.fna.gz depth.tsv truth.tsv; do
    gcloud storage cp "$B/binner/datasets/$ds/$f" "$D/$ds/" > /dev/null 2>&1 \
      || fail "fetch $ds/$f" 2
  done
  if gcloud storage cp "$B/binner/datasets/$ds/taxonomy/$CLS" "$D/$ds/taxonomy/" > /dev/null 2>&1; then
    echo "$ds: classification from the bucket (an earlier attempt)"
  else
    NEED="$NEED $ds"
  fi
done
echo "to classify:${NEED:- none}"

if [ -n "$NEED" ]; then
  echo "[$(stamp)] database download"
  t0=$(date +%s)
  timeout 60m "$MB/aria2c" -x 16 -s 32 -k 64M --file-allocation=falloc --max-tries=10 \
    --retry-wait=10 --summary-interval=60 --console-log-level=warn --auto-file-renaming=false \
    -d "$D" -o gtdb226.tar.gz "$URL_S3" "$URL_S3_REGIONAL" > "$D/logs/download.log" 2>&1
  rc=$?
  grep -h "DL:\|ERR\|error" "$D/logs/download.log" | tail -n 3
  echo "aria2c exit $rc after $(( $(date +%s) - t0 )) s: $(du -sh "$D/gtdb226.tar.gz" | cut -f1)"
  [ "$rc" = 0 ] || fail "download" 3
  echo "[$(stamp)] unpacking"
  t0=$(date +%s)
  timeout 60m "$MB/rapidgzip" -d -c -P 32 "$D/gtdb226.tar.gz" 2>> "$D/logs/download.log" \
    | timeout 60m tar -xf - -C "$D/db" 2>> "$D/logs/download.log"
  rc=$?
  echo "unpacking exit $rc after $(( $(date +%s) - t0 )) s"
  rm -f "$D/gtdb226.tar.gz"
  [ "$rc" = 0 ] || fail "unpacking" 3
  DB="$(dirname "$(find "$D/db" -maxdepth 3 -name db.parameters | head -1)")"
  [ -n "$DB" ] && [ -d "$DB" ] || fail "no db.parameters under $D/db" 4
  echo "database at $DB: $(du -sh "$DB" | cut -f1)"
  cp "$DB/db.parameters" "$D/logs/db-parameters.log"

  for ds in $NEED; do
    echo "[$(stamp)] $ds: eligible contigs"
    pixi run python - "$D/$ds/contigs.fna.gz" "$D/$ds-eligible.fna" <<'EOF' || fail "$ds eligible" 5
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
    limit=$(( $(left) - RUN_RESERVE_MIN ))
    [ "$limit" -gt 10 ] || fail "$ds: no time left to classify" 6
    echo "[$(stamp)] $ds: classification (timeout $limit min)"
    t0=$(date +%s)
    timeout "${limit}m" "$MB/metabuli" classify --seq-mode 3 --lineage 1 --match-per-kmer 8 \
      --threads 32 --max-ram "$MAXRAM" "$D/$ds-eligible.fna" "$DB" "$D/out" "$ds" \
      > "$D/logs/classify-$ds.log" 2>&1
    rc=$?
    echo "$ds: classify exit $rc after $(( $(date +%s) - t0 )) s"
    grep "Reference k-mer search\|Query k-mer number\|Time for processing\|match-per-kmer" \
      "$D/logs/classify-$ds.log" | tail -n 6
    [ "$rc" = 0 ] || fail "$ds classification" 6
    gzip -c "$D/out/${ds}_classifications.tsv" > "$D/$ds/taxonomy/$CLS"
    cp "$D/out/${ds}_report.tsv" "$D/$ds/taxonomy/$REPORT"
    gcloud storage cp "$D/$ds/taxonomy/$CLS" "$D/$ds/taxonomy/$REPORT" \
      "$B/binner/datasets/$ds/taxonomy/" > /dev/null 2>&1 || fail "$ds upload" 7
    rm -f "$D/$ds-eligible.fna"
  done
  rm -rf "$D/db"
fi

echo "[$(stamp)] taxa files"
for ds in $SITES; do
  pixi run binner taxa --metabuli "$D/$ds/taxonomy/$CLS" --out "$D/$ds/taxonomy/$TAXA" \
    || fail "$ds taxa file" 8
  sha256sum "$D/$ds/taxonomy/$CLS" "$D/$ds/taxonomy/$TAXA"
  gcloud storage cp "$D/$ds/taxonomy/$TAXA" "$B/binner/datasets/$ds/taxonomy/" > /dev/null 2>&1 \
    || fail "$ds taxa upload" 8
done

echo "[$(stamp)] binbench runs"
gcloud storage cp "$B/binner/refs/semibin2-marker.hmm" "$D/" > /dev/null 2>&1 || fail "refs" 9
pixi run binbench refs --from "$D/semibin2-marker.hmm" || fail "refs install" 9
gcloud storage cp "$B/binner/runs/E051/marker-cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1 \
  || fail "fetch E051 marker caches" 9
rcs=0
for ds in $SITES; do
  dest="$OUT/$ds"
  if gcloud storage ls "$dest/run.jsonl" > /dev/null 2>&1; then
    echo "skip $ds (run done before)"
    continue
  fi
  [ "$(left)" -gt 5 ] || { echo "no time left for $ds's run"; rcs=10; continue; }
  echo "[$(stamp)] start $ds (timeout $(left) min)"
  before=$(cat "$BINNER_RESULTS/runs.jsonl" 2> /dev/null | wc -l)
  timeout "$(left)m" pixi run binbench run --dataset "$ds" --config configs/e055-taxonomy.yaml \
    --label E056-taxa --threads 32 > "$D/logs/run-$ds.log" 2>&1
  rc=$?
  after=$(cat "$BINNER_RESULTS/runs.jsonl" 2> /dev/null | wc -l)
  if [ "$rc" = 0 ] && [ "$after" -gt "$before" ]; then
    tail -1 "$BINNER_RESULTS/runs.jsonl" > "$D/logs/$ds.jsonl"
    run_id=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' \
      "$D/logs/$ds.jsonl")
    gcloud storage cp -r "$BINNER_RUNS/$run_id" "$dest/" > /dev/null 2>&1
    gcloud storage cp "$D/logs/$ds.jsonl" "$dest/run.jsonl" > /dev/null 2>&1  # last: done mark
  elif [ "$rc" = 0 ]; then
    rc=99  # finished without a run log line: should not happen
  fi
  echo "$rc" > "$D/logs/$ds.rc"
  gcloud storage cp "$D/logs/$ds.rc" "$dest/$BINNER_JOB_ID.rc" > /dev/null 2>&1
  echo "[$(stamp)] end $ds exit $rc"
  grep -v "UserWarning\|warnings.warn" "$D/logs/run-$ds.log" | tail -c 800; echo
  [ "$rc" = 0 ] || rcs=$rc
done
kill "$SAMPLER"
upload_logs
echo "== exit $rcs"
exit "$rcs"
