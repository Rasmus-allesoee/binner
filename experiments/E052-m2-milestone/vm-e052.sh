#!/usr/bin/env bash
# E052 on the VM (scripts/gcp.sh run --spot, n2-standard-32): M2's first milestone run
# on the sealed test sites cami2-airways and cami2-urogenital. Every score is a
# milestone access (`--milestone`), made here from the job's clean, pushed commit.
#
# Phase 1, alone on the machine so its runtime compares with E051's dev runs:
#   v0 with configs/default.yaml (D030) on Airways, then Urogenital (`binbench run`).
# Phase 2, three lanes side by side:
#   1. SemiBin2 on Airways (split-contig depth, five samples at a time, 32 threads);
#   2. SemiBin2 on Urogenital (the same);
#   3. the perfect-bin ceiling of both sites (the truth file scored as bins), then VAMB
#      and MetaBAT2 (4 threads each) on Airways, then on Urogenital.
# Each baseline goes to binner/baselines/ (`binbench baseline --upload`) and is then
# scored with `binbench eval --tool-meta`, as in E047.
#
# Every scored part gets its own results folder, so its run.jsonl and test-ledger.jsonl
# hold only its own line (lanes never append to a shared log). Each part goes to
# $BINNER_BUCKET/binner/runs/E052/<site>-<method>/ as it ends: its log and exit code
# (<job id>.log, <job id>.rc) and, if it succeeded, its run folder (metrics; for v0 also
# bins, candidates.npz, run.json, selection.tsv), its ledger line (ledger-<run id>.jsonl)
# and, last, its run log line (run.jsonl). The VM's service account cannot overwrite
# objects, so logs carry the job id and ledger lines the run id. A rerun after a Spot
# preemption skips every part whose run.jsonl exists, and scores a baseline whose bins
# were uploaded (baseline-folder.txt) without running the tool again. The memory log
# (free -m and the three largest processes, every 30 s) comes at the end.
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E052"
export BINNER_RUNS="$D/runs"
mkdir -p "$BINNER_RUNS" "$D/results" "$D/logs" "$D/out"
SITES="cami2-airways cami2-urogenital"
MILESTONE="M2 first milestone run (E052): v0 with configs/default.yaml (D030) and tier 1 (SemiBin2 from split depth, VAMB, MetaBAT2) on the sealed test sites"

for e in default metabat2 vamb semibin2; do pixi install --frozen -e "$e" || exit 1; done
gcloud storage cp "$B/binner/refs/semibin2-marker.hmm" "$D/" || exit 2
pixi run binbench refs --from "$D/semibin2-marker.hmm" || exit 3
for ds in $SITES; do  # contigs, depth, truth and split depth
  gcloud storage cp -r "$B/binner/datasets/$ds" "$D/" > "$D/logs/fetch-$ds.log" 2>&1 \
    || { echo "fetch $ds failed"; exit 4; }
done
nproc; free -g; df -h "$D"

( while sleep 30; do
    echo "$(date -u +%FT%TZ) $(free -m | awk 'NR==2 {print $3, $7}')" \
      "$(ps -eo rss=,comm= --sort=-rss | head -3 | awk '{printf "%s:%d ", $2, $1 / 1024}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!

stamp() { date -u +%FT%TZ; }
done_before() { gcloud storage ls "$OUT/$1/run.jsonl" > /dev/null 2>&1; }

finish() {  # part exit-code results-folder: upload the scored run, its log and exit code
  local name=$1 rc=$2 res=$3 dest="$OUT/$1" run_id
  if [ "$rc" = 0 ] && [ -s "$res/runs.jsonl" ]; then
    run_id=$(python3 -c 'import json,sys; print(json.loads(open(sys.argv[1]).readline())["run_id"])' \
      "$res/runs.jsonl")
    gcloud storage cp -r "$BINNER_RUNS/$run_id" "$dest/" > /dev/null 2>&1
    gcloud storage cp "$res/test-ledger.jsonl" "$dest/ledger-$run_id.jsonl" > /dev/null 2>&1
    gcloud storage cp "$res/runs.jsonl" "$dest/run.jsonl" > /dev/null 2>&1  # last: the done mark
  elif [ "$rc" = 0 ]; then
    rc=99  # scored without a run log line: should not happen
  fi
  gcloud storage cp "$D/logs/$name.log" "$dest/$BINNER_JOB_ID.log" > /dev/null 2>&1
  echo "$rc" > "$D/logs/$name.rc"
  gcloud storage cp "$D/logs/$name.rc" "$dest/$BINNER_JOB_ID.rc" > /dev/null 2>&1
  echo "$name $rc" >> "$D/rc.txt"
  echo "[$(stamp)] end $name exit $rc"
  tail -c 400 "$D/logs/$name.log"; echo
}

run_v0() {  # site
  local ds=$1 name="$1-v0" res="$D/results/$1-v0" rc
  done_before "$name" && { echo "[$(stamp)] skip $name (done before)"; return 0; }
  mkdir -p "$res"
  echo "[$(stamp)] start $name"
  BINNER_RESULTS="$res" pixi run binbench run --dataset "$ds" --config configs/default.yaml \
    --label E052-v0 --threads 32 --milestone "$MILESTONE" > "$D/logs/$name.log" 2>&1
  rc=$?
  finish "$name" "$rc" "$res"
}

score() {  # part site bins label [tool-meta]: binbench eval in the part's own results folder
  local name=$1 ds=$2 bins=$3 label=$4 meta=${5:-} res="$D/results/$1"
  mkdir -p "$res"
  BINNER_RESULTS="$res" pixi run binbench eval --dataset "$ds" --bins "$bins" --label "$label" \
    ${meta:+--tool-meta "$meta"} --milestone "$MILESTONE" >> "$D/logs/$name.log" 2>&1
  local rc=$?
  finish "$name" "$rc" "$res"
}

oracle() {  # site: perfect bins (every contig in its true genome) give the site's ceiling
  local ds=$1 name="$1-oracle"
  done_before "$name" && { echo "[$(stamp)] skip $name (done before)"; return 0; }
  echo "[$(stamp)] start $name"
  : > "$D/logs/$name.log"
  score "$name" "$ds" "$D/$ds/truth.tsv" E052-oracle
}

baseline() {  # site tool threads
  local ds=$1 tool=$2 threads=$3 name="$1-$2" out="$D/out/$1/$2" folder rc
  done_before "$name" && { echo "[$(stamp)] skip $name (done before)"; return 0; }
  echo "[$(stamp)] start $name"
  : > "$D/logs/$name.log"
  folder=$(gcloud storage cat "$OUT/$name/baseline-folder.txt" 2> /dev/null)
  if [ -n "$folder" ]; then  # the tool finished in an earlier job; only scoring is left
    rm -rf "$out"; mkdir -p "$out"
    gcloud storage cp "${folder}bins.tsv" "${folder}baseline.json" "$out/" >> "$D/logs/$name.log" 2>&1
    rc=$?
  else
    rm -rf "$out"
    pixi run binbench baseline --tool "$tool" --dataset "$ds" --out "$out" \
      --threads "$threads" --upload >> "$D/logs/$name.log" 2>&1
    rc=$?
    folder=$(grep -o '^uploaded to gs://.*' "$D/logs/$name.log" | tail -1 | cut -d' ' -f3)
    if [ "$rc" = 0 ] && [ -n "$folder" ]; then
      echo "$folder" | gcloud storage cp - "$OUT/$name/baseline-folder.txt" > /dev/null 2>&1
    fi
  fi
  if [ "$rc" != 0 ]; then finish "$name" "$rc" "$D/results/$name"; return; fi
  score "$name" "$ds" "$out/bins.tsv" "E052-$tool" "$out/baseline.json"
}

echo "[$(stamp)] phase 1: v0 alone"
for ds in $SITES; do run_v0 "$ds"; done

echo "[$(stamp)] phase 2: baselines and ceilings"
lane_small() {
  for ds in $SITES; do oracle "$ds"; done
  for ds in $SITES; do
    baseline "$ds" vamb 4
    baseline "$ds" metabat2 4
  done
}
baseline cami2-airways semibin2 32 & LANE1=$!
baseline cami2-urogenital semibin2 32 & LANE2=$!
lane_small & LANE3=$!
wait "$LANE1" "$LANE2" "$LANE3"

kill "$SAMPLER"
gcloud storage cp "$D/logs/memory.log" "$OUT/memory-$BINNER_JOB_ID.log" > /dev/null 2>&1
echo "== exit codes"
cat "$D/rc.txt" 2> /dev/null
# The job fails if any part failed.
! awk '$2 != 0' "$D/rc.txt" 2> /dev/null | grep -q .
