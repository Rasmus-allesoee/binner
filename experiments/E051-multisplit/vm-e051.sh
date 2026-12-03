#!/usr/bin/env bash
# E051 on the VM (scripts/gcp.sh run --spot, n2-standard-32): v0 in three multi-split
# settings on the multi-split dev sites, scored with `binbench run` (multi-split
# scoring from the cards).
#
# Sites in order Gastrointestinal, Skin, Oral; per site configs/e051-sc.yaml,
# e051-sc-noseeds.yaml and e051-cs.yaml (labels E051-sc, E051-sc-noseeds, E051-cs).
# The marker table is cached per site, so a site's three runs share one marker search.
#
# Every run goes to $BINNER_BUCKET/binner/runs/E051/<site>-<setting>/ as it ends: its
# log and exit code (<job id>.log, <job id>.rc) and, if it succeeded, its run folder
# (bins, candidates.npz, run.json, selection.tsv, metrics) and its line of the run log
# (run.jsonl). The VM's service account cannot overwrite objects, so per-job names.
# A rerun after a Spot preemption skips every run whose run.jsonl exists. The marker
# caches follow each run; the memory log (free -m every 30 s) comes at the end.
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E051"
export BINNER_RESULTS="$D/results" BINNER_RUNS="$D/runs"
mkdir -p "$BINNER_RESULTS" "$BINNER_RUNS" "$D/logs"
SITES="cami2-gastrointestinal cami2-skin cami2-oral"
SETTINGS="sc sc-noseeds cs"

pixi install --frozen -e default || exit 1
gcloud storage cp "$B/binner/refs/semibin2-marker.hmm" "$D/" || exit 2
pixi run binbench refs --from "$D/semibin2-marker.hmm" || exit 3
for ds in $SITES; do
  mkdir -p "$D/$ds"
  for f in contigs.fna.gz depth.tsv truth.tsv; do  # not the BAMs or split depth
    gcloud storage cp "$B/binner/datasets/$ds/$f" "$D/$ds/" > /dev/null 2>&1 \
      || { echo "fetch $ds/$f failed"; exit 4; }
  done
done
mkdir -p "$BINNER_RUNS/cache"  # a rerun reuses marker tables an earlier job wrote
gcloud storage cp "$OUT/marker-cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1 || true
nproc; free -g

( while sleep 30; do echo "$(date -u +%FT%TZ) $(free -m | awk 'NR==2 {print $3, $7}')"; done ) \
  > "$D/logs/memory.log" &
SAMPLER=$!

run_one() {  # site setting
  local ds=$1 name=$2 dest="$OUT/$1-$2"
  if gcloud storage ls "$dest/run.jsonl" > /dev/null 2>&1; then
    echo "[$(date -u +%FT%TZ)] skip $ds $name (done before)"
    return 0
  fi
  echo "[$(date -u +%FT%TZ)] start $ds $name"
  local before after rc run_id
  before=$(wc -l < "$BINNER_RESULTS/runs.jsonl" 2> /dev/null || echo 0)
  pixi run binbench run --dataset "$ds" --config "configs/e051-$name.yaml" \
    --label "E051-$name" --threads 32 > "$D/logs/$ds-$name.log" 2>&1
  rc=$?
  after=$(wc -l < "$BINNER_RESULTS/runs.jsonl" 2> /dev/null || echo 0)
  if [ "$rc" = 0 ] && [ "$after" -gt "$before" ]; then
    tail -1 "$BINNER_RESULTS/runs.jsonl" > "$D/logs/$ds-$name.jsonl"
    run_id=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' \
      "$D/logs/$ds-$name.jsonl")
    gcloud storage cp -r "$BINNER_RUNS/$run_id" "$dest/" > /dev/null 2>&1
    gcloud storage cp "$D/logs/$ds-$name.jsonl" "$dest/run.jsonl" > /dev/null 2>&1
  fi
  gcloud storage cp "$D/logs/$ds-$name.log" "$dest/$BINNER_JOB_ID.log" > /dev/null 2>&1
  echo "$rc" > "$D/logs/$ds-$name.rc"
  gcloud storage cp "$D/logs/$ds-$name.rc" "$dest/$BINNER_JOB_ID.rc" > /dev/null 2>&1
  gcloud storage cp --no-clobber "$BINNER_RUNS"/cache/markers-*.tsv "$OUT/marker-cache/" \
    > /dev/null 2>&1
  echo "$ds $name $rc" >> "$D/rc.txt"
  echo "[$(date -u +%FT%TZ)] end $ds $name exit $rc"
  tail -c 600 "$D/logs/$ds-$name.log"; echo
}

for ds in $SITES; do
  for name in $SETTINGS; do run_one "$ds" "$name"; done
done
kill "$SAMPLER"
gcloud storage cp "$D/logs/memory.log" "$OUT/memory-$BINNER_JOB_ID.log" > /dev/null 2>&1
echo "== exit codes"
cat "$D/rc.txt" 2> /dev/null
# The job fails if any run failed.
! awk '$3 != 0' "$D/rc.txt" 2> /dev/null | grep -q .
