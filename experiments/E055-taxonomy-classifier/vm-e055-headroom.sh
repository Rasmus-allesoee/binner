#!/usr/bin/env bash
# E055 on the VM (scripts/gcp.sh run --spot, n2-standard-32): E054's label uses with
# Metabuli's labels on Skin (headroom.py), after vm-e055.sh classified Skin's contigs.
# One Leiden grid takes 53 minutes on the Mac and about 10 on this VM, hence the job.
# Truth and CAMI's taxonomy are used here only; nothing feeds src/binner.
#
# Inputs from the bucket: Skin's contigs, depth and truth; E053's Skin run folder; E051's
# marker caches; CAMI's taxonomy files; the classification
# (binner/datasets/cami2-skin/taxonomy/). Two processes, as in E054: the Leiden grids
# (fork workers on Linux), then the selections. Each runs under a timeout, so a hang ends
# before the VM's cap. Outputs to $BINNER_BUCKET/binner/runs/E055/: headroom-cami2-skin.json,
# the logs, and the cached Leiden labels (cache/), so later analyses need no new grids.
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E055"
HERE=experiments/E055-taxonomy-classifier
SITE=cami2-skin
export BINNER_RUNS="$D/runs" E054_CACHE="$D/cache" E055_CACHE="$D/cache"
mkdir -p "$BINNER_RUNS/cache" "$D/logs" "$D/cami2-taxonomy" "$D/$SITE" "$D/cache"

pixi install --frozen -e default || exit 1
gcloud storage cp "$B/binner/refs/semibin2-marker.hmm" "$D/" > /dev/null 2>&1 || exit 2
pixi run binbench refs --from "$D/semibin2-marker.hmm" || exit 3
for f in contigs.fna.gz depth.tsv truth.tsv; do
  gcloud storage cp "$B/binner/datasets/$SITE/$f" "$D/$SITE/" > /dev/null 2>&1 \
    || { echo "fetch $f failed"; exit 4; }
done
for ds in cami2-gastrointestinal cami2-oral; do  # E054's taxonomy.py reads every site's truth
  mkdir -p "$D/$ds"
  gcloud storage cp "$B/binner/datasets/$ds/truth.tsv" "$D/$ds/" > /dev/null 2>&1 \
    || { echo "fetch $ds truth failed"; exit 4; }
done
gcloud storage cp "$B/binner/datasets/$SITE/taxonomy/metabuli-gtdb226-classifications.tsv.gz" \
  "$D/$SITE/" > /dev/null 2>&1 || { echo "fetch classification failed"; exit 4; }
run_id=$(gcloud storage ls "$B/binner/runs/E053/$SITE/" | grep -o '[0-9]\{8\}T[0-9]\{6\}Z-[0-9a-f]\{6\}' | head -1)
[ -n "$run_id" ] || { echo "no E053 run for $SITE"; exit 5; }
gcloud storage cp -r "$B/binner/runs/E053/$SITE/$run_id" "$BINNER_RUNS/" > /dev/null 2>&1 \
  || { echo "fetch E053 run $run_id failed"; exit 5; }
gcloud storage cp "$B/binner/runs/E051/marker-cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1 \
  || { echo "fetch E051 marker caches failed"; exit 6; }
gcloud storage cp "$B/binner/datasets/cami2-taxonomy/*" "$D/cami2-taxonomy/" > /dev/null 2>&1 \
  || { echo "fetch taxonomy failed"; exit 7; }
(cd "$D/cami2-taxonomy" && tar -xzf taxdump_cami2_toy.tar.gz nodes.dmp names.dmp) || exit 7
pixi run python experiments/E054-taxonomy-headroom/taxonomy.py || exit 8
nproc; free -g

( while sleep 60; do echo "$(date -u +%FT%TZ) mem_used_mb=$(free -m | awk 'NR==2 {print $3}')"; done ) \
  > "$D/logs/memory.log" &
SAMPLER=$!

echo "[$(date -u +%FT%TZ)] Leiden grids"
timeout 150m pixi run python "$HERE/headroom.py" --phase leiden --threads 32 \
  > "$D/logs/headroom.log" 2>&1
rc=$?
echo "leiden phase exit $rc"
if [ "$rc" = 0 ]; then
  echo "[$(date -u +%FT%TZ)] selections"
  timeout 100m pixi run python "$HERE/headroom.py" --phase all --threads 32 --workers 20 \
    >> "$D/logs/headroom.log" 2>&1
  rc=$?
  echo "select phase exit $rc"
fi
kill "$SAMPLER"
grep -v "WARN\|⚠\|│\|╭\|╰\|·\|help:\|= \"12\"" "$D/logs/headroom.log" | tail -n 40
[ "$rc" = 0 ] && gcloud storage cp "$HERE/headroom-$SITE.json" "$OUT/headroom-$SITE.json" > /dev/null 2>&1
gcloud storage cp "$D/cache/*-labels-*.npy" "$OUT/cache/" > /dev/null 2>&1
for f in "$D"/logs/*.log; do
  gcloud storage cp "$f" "$OUT/$(basename "$f" .log)-$BINNER_JOB_ID.log" > /dev/null 2>&1
done
echo "== exit $rc"
exit "$rc"
