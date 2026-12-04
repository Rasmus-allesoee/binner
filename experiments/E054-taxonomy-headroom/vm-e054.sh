#!/usr/bin/env bash
# E054 on the VM (scripts/gcp.sh run --spot, n2-standard-32): the taxonomy headroom
# diagnostic (headroom.py --graph) on the three multi-split dev sites, from E053's logged
# runs. Truth and CAMI's taxonomy are used here only; nothing feeds src/binner.
#
# Inputs from the bucket: the sites' contigs, depth and truth; E053's run folders; E051's
# marker caches (E053's runs reused them); CAMI's metadata.tsv files and taxdump
# (binner/datasets/cami2-taxonomy/). The run log is the repository's results/runs.jsonl
# (it lists E051's and E053's runs), so BINNER_RESULTS is left at its default.
#
# Sites in order Gastrointestinal, Skin, Oral. Each site's headroom-<site>.json and log
# go to $BINNER_BUCKET/binner/runs/E054/ as the site ends; the JSON is the done mark, and a
# rerun after a Spot preemption skips every site whose JSON is there. The memory log
# (free -m every 30 s) comes at the end.
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E054"
HERE=experiments/E054-taxonomy-headroom
export BINNER_RUNS="$D/runs" E054_CACHE="$D/e054-cache"
mkdir -p "$BINNER_RUNS/cache" "$D/logs" "$D/cami2-taxonomy"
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
  run_id=$(gcloud storage ls "$B/binner/runs/E053/$ds/" | grep -o '[0-9]\{8\}T[0-9]\{6\}Z-[0-9a-f]\{6\}' | head -1)
  [ -n "$run_id" ] || { echo "no E053 run for $ds"; exit 5; }
  gcloud storage cp -r "$B/binner/runs/E053/$ds/$run_id" "$BINNER_RUNS/" > /dev/null 2>&1 \
    || { echo "fetch E053 run $run_id failed"; exit 5; }
done
gcloud storage cp "$B/binner/runs/E051/marker-cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1 \
  || { echo "fetch E051 marker caches failed"; exit 6; }
gcloud storage cp "$B/binner/datasets/cami2-taxonomy/*" "$D/cami2-taxonomy/" > /dev/null 2>&1 \
  || { echo "fetch taxonomy failed"; exit 7; }
(cd "$D/cami2-taxonomy" && tar -xzf taxdump_cami2_toy.tar.gz nodes.dmp names.dmp) || exit 7
pixi run python "$HERE/taxonomy.py" || exit 8
nproc; free -g

# Diagnosis of the first three jobs' hang: a spawn Leiden pool from a light and from a
# heavy main module (spawncheck.py). Logged, never fatal.
for heavy in 0 1; do
  E054_HEAVY_MAIN=$heavy timeout 5m pixi run python "$HERE/spawncheck.py" \
    > "$D/logs/spawncheck-$heavy.log" 2>&1
  echo "spawncheck heavy=$heavy exit $?: $(grep -h 'spawn pool ok\|Error' "$D/logs/spawncheck-$heavy.log" | head -2)"
  gcloud storage cp "$D/logs/spawncheck-$heavy.log" "$OUT/spawncheck-$heavy-$BINNER_JOB_ID.log" \
    > /dev/null 2>&1
done

( while sleep 30; do echo "$(date -u +%FT%TZ) $(free -m | awk 'NR==2 {print $3, $7}')"; done ) \
  > "$D/logs/memory.log" &
SAMPLER=$!

for ds in $SITES; do
  if gcloud storage ls "$OUT/headroom-$ds.json" > /dev/null 2>&1; then
    echo "[$(date -u +%FT%TZ)] skip $ds (done before)"
    continue
  fi
  echo "[$(date -u +%FT%TZ)] start $ds"
  # Two processes: the Leiden grids first (with fork workers: in E054's first three jobs
  # the grid's spawn workers could not reopen their semaphore and the job hung), then
  # every selection. A hang ends at the timeout instead of the VM's cap.
  timeout 90m pixi run python "$HERE/headroom.py" "$ds" --phase leiden --threads 32 \
    > "$D/logs/$ds-leiden.log" 2>&1
  rc=$?
  cat "$D/logs/$ds-leiden.log" >> "$D/logs/$ds.log"
  if [ "$rc" = 0 ]; then
    timeout 2h pixi run python "$HERE/headroom.py" "$ds" --graph --phase select --threads 32 \
      --workers 20 >> "$D/logs/$ds.log" 2>&1
    rc=$?
  fi
  gcloud storage cp "$D/logs/$ds.log" "$OUT/$ds-$BINNER_JOB_ID.log" > /dev/null 2>&1
  if [ "$rc" = 0 ]; then
    gcloud storage cp "$HERE/headroom-$ds.json" "$OUT/headroom-$ds.json" > /dev/null 2>&1
  fi
  echo "$ds $rc" >> "$D/rc.txt"
  echo "[$(date -u +%FT%TZ)] end $ds exit $rc"
  tail -c 1500 "$D/logs/$ds.log"; echo
  [ "$rc" = 0 ] || break  # a failed site most likely means a bug: stop the VM early
done
kill "$SAMPLER"
gcloud storage cp "$D/logs/memory.log" "$OUT/memory-$BINNER_JOB_ID.log" > /dev/null 2>&1
echo "== exit codes"
cat "$D/rc.txt" 2> /dev/null
# The job fails if any site failed.
! awk '$2 != 0' "$D/rc.txt" 2> /dev/null | grep -q .
