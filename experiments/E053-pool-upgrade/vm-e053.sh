#!/usr/bin/env bash
# E053 on the VM (scripts/gcp.sh run --spot, n2-standard-32): v0 with E053's pool
# (configs/e053.yaml) on the multi-split dev sites, scored with `binbench run`. It checks
# the offline result end to end and measures the runtime against E051's SC runs.
#
# Sites in order Gastrointestinal, Skin, Oral (label E053). E051's marker tables are
# reused from the bucket (same contigs, same panel), so no site repeats its marker search.
#
# Every run goes to $BINNER_BUCKET/binner/runs/E053/<site>/ as it ends: its log and exit
# code (<job id>.log, <job id>.rc) and, if it succeeded, its run folder and, last, its
# line of the run log (run.jsonl, the done mark). A rerun after a Spot preemption skips
# every site whose run.jsonl exists. The memory log (free -m every 30 s) comes at the end.
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E053"
export BINNER_RESULTS="$D/results" BINNER_RUNS="$D/runs"
mkdir -p "$BINNER_RESULTS" "$BINNER_RUNS/cache" "$D/logs"
SITES="cami2-gastrointestinal cami2-skin cami2-oral"

pixi install --frozen -e default || exit 1
gcloud storage cp "$B/binner/refs/semibin2-marker.hmm" "$D/" || exit 2
pixi run binbench refs --from "$D/semibin2-marker.hmm" || exit 3
for ds in $SITES; do
  mkdir -p "$D/$ds"
  for f in contigs.fna.gz depth.tsv truth.tsv; do
    gcloud storage cp "$B/binner/datasets/$ds/$f" "$D/$ds/" > /dev/null 2>&1 \
      || { echo "fetch $ds/$f failed"; exit 4; }
  done
done
gcloud storage cp "$B/binner/runs/E051/marker-cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1 \
  || { echo "fetch E051 marker caches failed"; exit 5; }
nproc; free -g

( while sleep 30; do echo "$(date -u +%FT%TZ) $(free -m | awk 'NR==2 {print $3, $7}')"; done ) \
  > "$D/logs/memory.log" &
SAMPLER=$!

run_one() {  # site
  local ds=$1 dest="$OUT/$1"
  if gcloud storage ls "$dest/run.jsonl" > /dev/null 2>&1; then
    echo "[$(date -u +%FT%TZ)] skip $ds (done before)"
    return 0
  fi
  echo "[$(date -u +%FT%TZ)] start $ds"
  local before after rc run_id
  before=$(wc -l < "$BINNER_RESULTS/runs.jsonl" 2> /dev/null || echo 0)
  pixi run binbench run --dataset "$ds" --config configs/e053.yaml --label E053 \
    --threads 32 > "$D/logs/$ds.log" 2>&1
  rc=$?
  after=$(wc -l < "$BINNER_RESULTS/runs.jsonl" 2> /dev/null || echo 0)
  if [ "$rc" = 0 ] && [ "$after" -gt "$before" ]; then
    tail -1 "$BINNER_RESULTS/runs.jsonl" > "$D/logs/$ds.jsonl"
    run_id=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' \
      "$D/logs/$ds.jsonl")
    gcloud storage cp -r "$BINNER_RUNS/$run_id" "$dest/" > /dev/null 2>&1
    gcloud storage cp "$D/logs/$ds.jsonl" "$dest/run.jsonl" > /dev/null 2>&1  # last: done mark
  elif [ "$rc" = 0 ]; then
    rc=99  # finished without a run log line: should not happen
  fi
  gcloud storage cp "$D/logs/$ds.log" "$dest/$BINNER_JOB_ID.log" > /dev/null 2>&1
  echo "$rc" > "$D/logs/$ds.rc"
  gcloud storage cp "$D/logs/$ds.rc" "$dest/$BINNER_JOB_ID.rc" > /dev/null 2>&1
  echo "$ds $rc" >> "$D/rc.txt"
  echo "[$(date -u +%FT%TZ)] end $ds exit $rc"
  tail -c 600 "$D/logs/$ds.log"; echo
}

for ds in $SITES; do run_one "$ds"; done
kill "$SAMPLER"
gcloud storage cp "$D/logs/memory.log" "$OUT/memory-$BINNER_JOB_ID.log" > /dev/null 2>&1
echo "== exit codes"
cat "$D/rc.txt" 2> /dev/null
# The job fails if any run failed.
! awk '$2 != 0' "$D/rc.txt" 2> /dev/null | grep -q .
