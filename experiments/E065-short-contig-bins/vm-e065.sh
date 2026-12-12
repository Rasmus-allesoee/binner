#!/usr/bin/env bash
# E065 on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): diagnosis, then runs.
#
# Usage: bash vm-e065.sh BUDGET_MIN STEP [STEP ...]
# Steps, in the given order; each is logged and uploaded on its own to
# binner/runs/E065/<job>/ and a failing step does not stop the others:
#   sep:SITE           separability.py on cami2-SITE (truth; kNN shares and the genome-model
#                      oracle)
#   linker:SITE[:MIN]  the linker (linker/, Rust) on cami2-SITE at a minimum overlap of MIN
#                      (default 31), then link_eval.py (truth)
#   pooled:SITE:CONFIG:NAME[:MIN[:em]]   pooled.py on those pieces and the default's logged
#                      run, scored and logged with `binbench eval` as E065-NAME, then
#                      gains.py; with `em`, depth over pieces from the saved read classes;
#                      a NAME starting with `alone` bins all pieces, without the run's bins
#   pass:SITE:CONFIG:NAME[:KEY=VALUE,...]   pass_src.py (the pooled pass of src/binner on
#                      the default's logged run) with the config keys changed as given,
#                      scored and logged as E065-NAME, then gains.py; a NAME ending in
#                      `-em` takes the pieces' depth from the saved read classes, and one
#                      starting with `alone` bins every piece without the run's bins
#   dry:SITE:CONFIG:NAME   as pass, but the bins are only saved, not scored (the holdout,
#                      before the choice is frozen); score:SITE:NAME scores them later
#   link               diagnose_marine.py (marine's positions: real coverage, perfect
#                      overlap linking)
#   run:SITE:CONFIG:LABEL   `binbench run` of configs/CONFIG.yaml with the `sam` depth; its
#                      folder and run-log line go to binner/runs/E065/<site>/LABEL/ (the
#                      line last: the done mark). A finished run is fetched, not run again.
#                      Then gains.py against the default's logged run.
#   residual:SITE:CONFIG:NAME   residual.py on the default's logged run (D043: E063-learned,
#                      on marine E064-default) with configs/CONFIG.yaml, scored and logged
#                      with `binbench eval` as E065-NAME, then gains.py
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
  log_run "$1" "$3" || return 1
  run_id=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$3-$1.jsonl")
  compare "$1" "$BINNER_RUNS/$run_id/binner/bins.tsv" "$3"
}
base_label() { [ "$1" = marine ] && echo E064-default || echo E063-learned; }
base_bins() {  # site: the default's logged run from the bucket; prints its bins.tsv
  local id src
  id=$(python3 -c '
import json, sys
rows = [json.loads(x) for x in open(sys.argv[1])]
rows = [r for r in rows if r.get("label") == sys.argv[2] and r.get("dataset") == sys.argv[3]]
print(rows[-1]["run_id"])' results/runs.jsonl "$(base_label "$1")" "cami2-$1") || return 1
  src="$B/binner/runs/E064/human/runs/$id"
  [ "$1" = marine ] && src="$B/binner/runs/E064/cami2-marine/E064-default/$id"
  [ -s "$BINNER_RUNS/$id/binner/bins.tsv" ] \
    || gcloud storage cp -r "$src" "$BINNER_RUNS/" > /dev/null 2>&1 || return 1
  echo "$BINNER_RUNS/$id/binner/bins.tsv"
}
compare() {  # site bins name
  local base; base=$(base_bins "$1") || return 1
  "$PY" $E/gains.py "cami2-$1" "$base" "$2" "$3"
}
residual() {  # site config name
  inputs "$1" && refs && base_bins "$1" || return 1
  local out="$D/out/$3-$1"
  timeout "$(( $(left) - 10 ))m" "$PY" $E/residual.py "cami2-$1" "$(base_label "$1")" "$2" "$out" || return 1
  gcloud storage cp "$out/bins.tsv" "$out/new-bins.tsv" "$out/pass/selection.tsv" \
    "$OUT/cami2-$1/E065-$3/" > /dev/null 2>&1
  pixi run binbench eval --dataset "cami2-$1" --bins "$out/bins.tsv" --label "E065-$3" || return 1
  log_run "$1" "E065-$3"
  compare "$1" "$out/bins.tsv" "$3"
}
linker() {  # site [min overlap]; sets PIECES
  local min="${2:-31}"; PIECES="$D/pieces/$1-$min"
  [ -s "$PIECES.fna" ] && return 0
  inputs "$1" || return 1
  mkdir -p "$D/pieces"
  if [ ! -x "$D/target/release/linker" ]; then
    CARGO_HOME="$D/cargo" CARGO_TARGET_DIR="$D/target" pixi exec -s rust -s c-compiler -s binutils -- bash -c '
      pick() { for t in "$@"; do command -v "$t" && return; done; ls "$CONDA_PREFIX"/bin/*-"$1" 2> /dev/null | head -1; }
      export CC="$(pick cc gcc)" AR="$(pick ar)"
      export CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER="$CC"
      cargo build --release --locked --manifest-path "$1/Cargo.toml"' _ "$E/linker" || return 1
    "$PY" $E/test_linker.py "$D/target/release/linker" || return 1
  fi
  "$D/target/release/linker" "$D/cami2-$1/contigs.fna.gz" C "$min" "$PIECES" || return 1
  "$PY" $E/link_eval.py "cami2-$1" "$PIECES"
}
classes() {  # site: the samples' equivalence classes (E060, E064)
  local src="$B/binner/runs/E060/cami2-$1/samples"
  [ "$1" = marine ] && src="$B/binner/runs/E064/cami2-marine/samples"
  mkdir -p "$D/classes/$1"
  ls "$D/classes/$1"/*.gz > /dev/null 2>&1 \
    || gcloud storage cp "$src/*.classes.tsv.gz" "$D/classes/$1/" > /dev/null 2>&1
}
pooled() {  # site config name [min overlap [em]]
  linker "$1" "${4:-31}" && refs && base_bins "$1" || return 1
  local out="$D/out/$3-$1" extra=()
  if [ "${5:-}" = em ]; then classes "$1" || return 1; extra=(--classes "$D/classes/$1"); fi
  case "$3" in alone*) extra+=(--alone) ;; esac
  timeout "$(( $(left) - 10 ))m" "$PY" $E/pooled.py "cami2-$1" "$(base_label "$1")" "$2" \
    "$PIECES" "$out" ${extra[@]+"${extra[@]}"} || return 1
  gcloud storage cp "$out/bins.tsv" "$out/new-bins.tsv" "$out/pass/selection.tsv" "$out/pass/run.json" \
    "$OUT/cami2-$1/E065-$3/" > /dev/null 2>&1
  pixi run binbench eval --dataset "cami2-$1" --bins "$out/bins.tsv" --label "E065-$3" || return 1
  log_run "$1" "E065-$3"
  compare "$1" "$out/bins.tsv" "$3"
}
dry() {  # site config name keys: the pooled pass, truth-free
  inputs "$1" && refs && base_bins "$1" || return 1
  local out="$D/out/$3-$1" folder=""
  case "$3" in *-em) classes "$1" || return 1; folder="$D/classes/$1" ;; esac
  ALONE="$(case "$3" in alone*) echo 1 ;; esac)" CLASSES="$folder" timeout "$(( $(left) - 10 ))m" "$PY" $E/pass_src.py "cami2-$1" "$(base_label "$1")" "$2" "$out" \
    ${4//,/ } || return 1
  gcloud storage cp "$out"/*.tsv "$out/stats.json" "$OUT/cami2-$1/E065-$3/" > /dev/null 2>&1
}
score() {  # site name: score saved bins
  inputs "$1" && base_bins "$1" || return 1
  local out="$D/out/$2-$1"
  mkdir -p "$out"
  [ -s "$out/bins.tsv" ] || get "$OUT/cami2-$1/E065-$2/bins.tsv" "$out/" || return 1
  pixi run binbench eval --dataset "cami2-$1" --bins "$out/bins.tsv" --label "E065-$2" || return 1
  log_run "$1" "E065-$2"
  compare "$1" "$out/bins.tsv" "$2"
}
pass() { dry "$@" && score "$1" "$3"; }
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
  IFS=: read -r name a b c d e <<< "$st"
  log="$D/logs/step-$(echo "$st" | tr ':=,' '---').log"
  echo "[$(stamp)] step $st"
  case "$name" in
    sep) sep "$a" > "$log" 2>&1 ;;
    link) link > "$log" 2>&1 ;;
    run) run_config "$a" "$b" "$c" > "$log" 2>&1 ;;
    linker) linker "$a" "$b" > "$log" 2>&1 ;;
    pooled) pooled "$a" "$b" "$c" "$d" "$e" > "$log" 2>&1 ;;
    pass) pass "$a" "$b" "$c" "$d" > "$log" 2>&1 ;;
    dry) dry "$a" "$b" "$c" "$d" > "$log" 2>&1 ;;
    score) score "$a" "$b" > "$log" 2>&1 ;;
    residual) residual "$a" "$b" "$c" > "$log" 2>&1 ;;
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
