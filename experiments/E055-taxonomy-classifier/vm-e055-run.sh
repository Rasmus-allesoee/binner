#!/usr/bin/env bash
# E055 on the VM (scripts/gcp.sh run --spot, n2-standard-32): v0's reference-assisted
# taxonomy mode (configs/e055-taxonomy.yaml) on Skin, scored with `binbench run` (label
# E055-taxa), so the offline result (headroom.py: 232 NC) gets a logged run. The taxa
# file comes from the bucket (binner/datasets/cami2-skin/taxonomy/), written by `binner
# taxa` from vm-e055.sh's classification. E051's marker tables are reused, as in E053.
#
# As vm-e053.sh: the run goes to $BINNER_BUCKET/binner/runs/E055/cami2-skin/ as it ends:
# its log and exit code (<job id>.log, <job id>.rc) and, if it succeeded, its run folder
# and, last, its line of the run log (run.jsonl, the done mark). A rerun after a Spot
# preemption skips the site if its run.jsonl exists. Fetch with fetch.py.
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E055"
DS=cami2-skin
export BINNER_RESULTS="$D/results" BINNER_RUNS="$D/runs"
mkdir -p "$BINNER_RESULTS" "$BINNER_RUNS/cache" "$D/logs" "$D/$DS/taxonomy"

pixi install --frozen -e default || exit 1
gcloud storage cp "$B/binner/refs/semibin2-marker.hmm" "$D/" > /dev/null 2>&1 || exit 2
pixi run binbench refs --from "$D/semibin2-marker.hmm" || exit 3
for f in contigs.fna.gz depth.tsv truth.tsv taxonomy/metabuli-gtdb226-taxa.tsv.gz; do
  gcloud storage cp "$B/binner/datasets/$DS/$f" "$D/$DS/$f" > /dev/null 2>&1 \
    || { echo "fetch $DS/$f failed"; exit 4; }
done
echo "6d765447b4b2db763b02f55a2804536a83032ffeb004eae09e6611a7675d2661  $D/$DS/taxonomy/metabuli-gtdb226-taxa.tsv.gz" \
  | sha256sum -c - || exit 4
gcloud storage cp "$B/binner/runs/E051/marker-cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1 \
  || { echo "fetch E051 marker caches failed"; exit 5; }
nproc; free -g

dest="$OUT/$DS"
if gcloud storage ls "$dest/run.jsonl" > /dev/null 2>&1; then
  echo "skip $DS (done before)"
  exit 0
fi
( while sleep 30; do echo "$(date -u +%FT%TZ) $(free -m | awk 'NR==2 {print $3, $7}')"; done ) \
  > "$D/logs/memory.log" &
SAMPLER=$!
echo "[$(date -u +%FT%TZ)] start $DS"
before=$(wc -l < "$BINNER_RESULTS/runs.jsonl" 2> /dev/null || echo 0)
timeout 90m pixi run binbench run --dataset "$DS" --config configs/e055-taxonomy.yaml \
  --label E055-taxa --threads 32 > "$D/logs/$DS.log" 2>&1
rc=$?
after=$(wc -l < "$BINNER_RESULTS/runs.jsonl" 2> /dev/null || echo 0)
kill "$SAMPLER"
if [ "$rc" = 0 ] && [ "$after" -gt "$before" ]; then
  tail -1 "$BINNER_RESULTS/runs.jsonl" > "$D/logs/$DS.jsonl"
  run_id=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' \
    "$D/logs/$DS.jsonl")
  gcloud storage cp -r "$BINNER_RUNS/$run_id" "$dest/" > /dev/null 2>&1
  gcloud storage cp "$D/logs/$DS.jsonl" "$dest/run.jsonl" > /dev/null 2>&1  # last: done mark
elif [ "$rc" = 0 ]; then
  rc=99  # finished without a run log line: should not happen
fi
gcloud storage cp "$D/logs/$DS.log" "$dest/$BINNER_JOB_ID.log" > /dev/null 2>&1
echo "$rc" > "$D/logs/$DS.rc"
gcloud storage cp "$D/logs/$DS.rc" "$dest/$BINNER_JOB_ID.rc" > /dev/null 2>&1
gcloud storage cp "$D/logs/memory.log" "$OUT/memory-$BINNER_JOB_ID.log" > /dev/null 2>&1
echo "[$(date -u +%FT%TZ)] end $DS exit $rc"
tail -c 1500 "$D/logs/$DS.log"; echo
echo "== exit $rc"
exit "$rc"
