#!/usr/bin/env bash
# E065 on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): diagnosis, then runs.
#
# Usage: bash vm-e065.sh BUDGET_MIN STEP [STEP ...]
# Steps, in the given order; each is logged and uploaded on its own to
# binner/runs/E065/<job>/ and a failing step does not stop the others:
#   sep:SITE           separability.py on cami2-SITE (truth; kNN shares and the genome-model
#                      oracle)
#   link               diagnose_marine.py (marine's positions: real coverage, perfect
#                      overlap linking)
#   run:SITE:CONFIG:LABEL   `binbench run` of configs/CONFIG.yaml with the `sam` depth; its
#                      folder and run-log line go to binner/runs/E065/<site>/LABEL/ (the
#                      line last: the done mark). A finished run is fetched, not run again.
set -uo pipefail
BUDGET_MIN="${1:?usage: vm-e065.sh BUDGET_MIN STEP [STEP ...]}"; shift
D="$BINNER_DATA"; B="$BINNER_BUCKET"; OUT="$B/binner/runs/E065"; E=experiments/E065-short-contig-bins
mkdir -p "$D/logs" "$D/scratch" "$D/results" "$D/runs/cache"
START=$(date +%s)
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
exists() { gcloud storage ls "$1" > /dev/null 2>&1; }
get() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }
fail() { echo "FAIL: $1"; gcloud storage cp "$D"/logs/*.log "$OUT/$BINNER_JOB_ID/" > /dev/null 2>&1; exit "$2"; }
nproc; free -g | head -2; df -h "$D" | tail -1
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!
export BINNER_RESULTS="$D/results" BINNER_RUNS="$D/runs" PIXI_CACHE_DIR="$D/pixi-cache"
export NUMBA_CACHE_DIR="$D/numba"
cp results/runs.jsonl "$BINNER_RESULTS/runs.jsonl"
for link in scratch data; do
  if [ -e "$link" ] && [ ! -L "$link" ]; then mv "$link" "$link.kept-$(date -u +%Y%m%d%H%M%S)"; fi
done
ln -sfn "$D/scratch" scratch; ln -sfn "$D" data
pixi install --frozen -e default > /dev/null || fail "pixi install" 2
PY="$PWD/.pixi/envs/default/bin/python"

inputs() {  # site
  local ds="cami2-$1" f
  mkdir -p "$D/$ds"
  for f in contigs.fna.gz truth.tsv depth-sam.tsv.gz; do
    [ -s "$D/$ds/$f" ] || get "$B/binner/datasets/$ds/$f" "$D/$ds/" || return 1
  done
}
refs() {
  [ -s "$D/semibin2-marker.hmm" ] && return 0
  get "$B/binner/refs/semibin2-marker.hmm" "$D/" || return 1
  pixi run binbench refs --from "$D/semibin2-marker.hmm" > /dev/null
}
log_run() {  # site label
  local dest="$OUT/cami2-$1/$2" line="$D/logs/$2-$1.jsonl" run_id
  python3 -c '
import json, sys
rows = [json.loads(x) for x in open(sys.argv[1])]
rows = [r for r in rows if r.get("label") == sys.argv[2] and r.get("dataset") == sys.argv[3]]
print(json.dumps(rows[-1], sort_keys=True))' "$BINNER_RESULTS/runs.jsonl" "$2" "cami2-$1" > "$line" || return 1
  run_id=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$line")
  gcloud storage cp -r "$BINNER_RUNS/$run_id" "$dest/" > /dev/null 2>&1 || return 1
  gcloud storage cp "$BINNER_RUNS"/cache/markers-*.tsv "$OUT/cache/" > /dev/null 2>&1
  get "$line" "$dest/run.jsonl" || return 1
  echo "$2 on $1: $run_id $(grep -o '"nc": [0-9]*' "$line" | head -2 | tr '\n' ' ')"
}
run_config() {  # site config label
  local dest="$OUT/cami2-$1/$3" run_id
  inputs "$1" && refs || return 1
  if exists "$dest/run.jsonl"; then
    get "$dest/run.jsonl" "$D/logs/$3-$1.jsonl" || return 1
    run_id=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$3-$1.jsonl")
    gcloud storage cp -r "$dest/$run_id" "$BINNER_RUNS/" > /dev/null 2>&1 || return 1
    cat "$D/logs/$3-$1.jsonl" >> "$BINNER_RESULTS/runs.jsonl"
    echo "fetched $3 on $1 ($run_id)"; return 0
  fi
  [ -e "$D/logs/cache.done" ] || { gcloud storage cp "$B/binner/runs/E064/human/cache/*" \
    "$B/binner/runs/E064/cami2-marine/cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1
    gcloud storage cp "$OUT/cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1; touch "$D/logs/cache.done"; }
  timeout "$(( $(left) - 10 ))m" pixi run binbench run --dataset "cami2-$1" --config "configs/$2.yaml" \
    --depth "$D/cami2-$1/depth-sam.tsv.gz" --label "$3" --threads "$(nproc)" || return 1
  log_run "$1" "$3"
}
sep() {  # marine's 18 M contigs: neighbours from 500 bp only (from 150 bp would take hours)
  local floors="150 500 1000"; [ "$1" = marine ] && floors="500 1000"
  inputs "$1" && timeout "$(( $(left) - 5 ))m" "$PY" $E/separability.py "cami2-$1" \
    --knn-floors $floors && "$PY" $E/report.py "cami2-$1"
}
link() {
  inputs marine || return 1
  mkdir -p "$D/mappings"
  gcloud storage cp "$B/binner/datasets/cami2-marine/mappings/*" "$D/mappings/" > /dev/null 2>&1 || return 1
  timeout "$(( $(left) - 5 ))m" "$PY" $E/diagnose_marine.py "$D/mappings"
}

for st in "$@"; do
  [ "$(left)" -gt 15 ] || { echo "no time left for $st"; continue; }
  IFS=: read -r name a b c <<< "$st"
  log="$D/logs/step-${st//:/-}.log"
  echo "[$(stamp)] step $st"
  case "$name" in
    sep) sep "$a" > "$log" 2>&1 ;;
    link) link > "$log" 2>&1 ;;
    run) run_config "$a" "$b" "$c" > "$log" 2>&1 ;;
    *) echo "unknown step $st" > "$log"; false ;;
  esac
  rc=$?
  tail -n 70 "$log"; echo "[$(stamp)] step $st exit $rc; $(tail -n 1 "$D/logs/memory.log")"
  get "$log" "$OUT/$BINNER_JOB_ID/"
  for f in "$E"/*.json; do
    [ -e "$f" ] && [ "$f" -nt "$D/logs/memory.log.start" ] && get "$f" "$OUT/$BINNER_JOB_ID/"
  done
  touch "$D/logs/memory.log.start"
done
kill "$SAMPLER"; get "$D/logs/memory.log" "$OUT/$BINNER_JOB_ID/"
echo "== exit 0"
