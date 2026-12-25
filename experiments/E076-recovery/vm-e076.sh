#!/usr/bin/env bash
# E076 on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): the paired validation of
# short-fragment views (configs/e076-frag-s8.yaml against configs/e076-ref-s8.yaml) on the
# cohort and Oral real. E073's vm-e073.sh with its own output folder, marker tables (no encoder
# trainings) from E072's cache, and a `cmp` gate between two runs.
#
# Usage: bash vm-e076.sh BUDGET_MIN STEP [STEP ...]
# Steps run in order; a finished step (its result in the bucket) is fetched or skipped, not
# repeated, and a failing step does not stop the others:
#   ds:ID               switch the dataset of the steps that follow (default DS3)
#   halves:SITE         every sample of the dataset's depth table: its reads
#                       (binner/reads/SITE/: S_1/S_2.fq.gz, or S.fq.gz interleaved) mapped as
#                       D039 (strobealign -M 200) to the dataset's contigs, through
#                       `binner depth sample --halves`; merges the halves into
#                       binner/datasets/ID/halves.tsv.gz and the depth into
#                       binner/runs/E076/depth/ID.tsv.gz, compared with the card's depth table
#   subhalves:FROM      the rows of FROM's halves table for this dataset's contigs -> its card
#   checkm2db           the CheckM2 database from the bucket (E070's copy), then its own test
#   run:CONFIG:LABEL    `binbench run` on the dataset (CheckM2 or truth) -> binner/runs/E076/runs/
#                       LABEL/; an encoder run's embedding.npz -> binner/runs/E076/emb/LABEL.npz
#   runf:CONFIG:LABEL:FROM  the same with --features binner/runs/E076/emb/FROM.npz
#   mix:NAME:SPEC       mix73.py: the embeddings of SPEC side by side -> binner/runs/E076/emb/
#                       NAME.npz; SPEC is SRC+SRC+..., SRC a path below binner/runs/ without
#                       .npz, optionally @A-B (members A to B)
#   pass:LABEL:MIN:N    the next N steps run only if run LABEL (this job's, or fetched) has
#                       NC >= MIN; otherwise, or with no such run, they are skipped
#   fail:LABEL:MIN:N    the next N steps run only if run LABEL has NC < MIN (skipped with no run)
#   cmp:A:B:N           the next N steps run only if run A's NC is at least run B's
#   pre:LABEL:NEW       run LABEL's bins without the label recruiter's additions
#                       (taxonomy-recruits.tsv, E076 iteration 9), scored by `binbench eval`
#                       on the dataset as run NEW -> binner/runs/E076/runs/NEW/run.jsonl
# E076_CACHE (default cache) names the stage cache's folder in binner/runs/E076/: the
# validation uses its own (cache-val), so that no probe training is reused and its encoder
# times are whole trainings.
# DS3 is prjna820119-megahit-s3 (no truth: CheckM2 scores every binning).
set -uo pipefail
BUDGET_MIN="${1:?usage: vm-e072.sh BUDGET_MIN STEP [STEP ...]}"; shift
D="${BINNER_DATA:?}"; B="${BINNER_BUCKET:?}"; OUT="$B/binner/runs/E076"
DS=prjna820119-megahit-s3; DSB="$B/binner/datasets/$DS"
JOB="${BINNER_JOB_ID:-local}"
mkdir -p "$D/logs" "$D/work"
W="$D/work"
START=$(date +%s)
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
exists() { gcloud storage ls "$1" > /dev/null 2>&1; }
get() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }
put() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }

echo "[$(stamp)] E076 job $JOB on $(hostname): $*"
T=$(nproc)
echo "threads $T; $(free -g | awk 'NR==2 {print $2 " GB"}'); budget $BUDGET_MIN min"
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!
trap 'kill $SAMPLER 2> /dev/null' EXIT
pixi install --frozen -e default > /dev/null || { echo "FAIL: pixi install default"; exit 2; }
PY="$PWD/.pixi/envs/default/bin/python"; BD="$PWD/.pixi/envs/default/bin/binner"
RES="$D/results"; RUNS="$D/runs"
mkdir -p "$RES" "$RUNS/cache"
export BINNER_RESULTS="$RES" BINNER_RUNS="$RUNS" NUMBA_CACHE_DIR="$D/numba"
[ -s "$RES/runs.jsonl" ] || cp results/runs.jsonl "$RES/runs.jsonl"
# The stage cache (markers, encoder trainings and their per-epoch checkpoints) survives a Spot
# reclaim: restored from the bucket now, copied back every 3 minutes and after every step.
CACHE_DIR=$("$PY" -c 'from binbench.datasets import cache_dir; print(cache_dir())')
mkdir -p "$CACHE_DIR"
sync_cache() { gcloud storage rsync -r -x '.*\.tmp.*' "$CACHE_DIR" "$OUT/${CACHE_NAME:-cache}" > /dev/null 2>&1; }
# E072's marker tables first (no encoder trainings: new seeds), then E076's own cache.
CACHE_NAME="${E076_CACHE:-cache}"
[[ "$CACHE_NAME" =~ ^cache[a-z0-9-]*$ ]] || { echo "FAIL: E076_CACHE must start with cache"; exit 2; }
gcloud storage rsync -r -x '.*checkm2/work-.*|encoder-.*' "$B/binner/runs/E072/cache" "$CACHE_DIR" > /dev/null 2>&1
gcloud storage rsync -r "$OUT/$CACHE_NAME" "$CACHE_DIR" > /dev/null 2>&1
echo "[$(stamp)] cache $CACHE_NAME"
echo "[$(stamp)] cache restored: $(ls "$CACHE_DIR" | grep -c '^encoder-') encoder files, $(ls "$CACHE_DIR" | grep -c '^markers-') marker tables"
( while sleep 180; do sync_cache; done ) &
SYNCER=$!
trap 'kill $SAMPLER $SYNCER 2> /dev/null' EXIT

run_id_of() { "$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$1.jsonl"; }

dataset() {  # the dataset's files (paths below its folder), from the bucket into $D/$DS/
  local f
  for f in "$@"; do
    mkdir -p "$(dirname "$D/$DS/$f")"
    [ -s "$D/$DS/$f" ] || get "$DSB/$f" "$D/$DS/$f" || return 1
  done
}

halves() {  # SITE: map every sample of the dataset's depth table, depth and halves (D039, E072)
  local site=$1 s t0 sb samples depth_files="" half_files="" r src
  if exists "$DSB/halves.tsv.gz"; then echo "[$(stamp)] halves $DS: in the bucket"; return 0; fi
  pixi install --frozen -e prep > /dev/null || return 1
  sb="$PWD/.pixi/envs/prep/bin/strobealign"
  dataset contigs.fna.gz depth-sam.tsv.gz || return 1
  samples=$(gzip -dc "$D/$DS/depth-sam.tsv.gz" | head -1 | tr '\t' '\n' | tail -n +2 | grep -v '_asm_em$' | tr '\n' ' ')
  echo "[$(stamp)] halves $DS: samples $samples"
  gzip -dc "$D/$DS/contigs.fna.gz" > "$W/ref.fa" || return 1
  t0=$(date +%s)
  "$sb" -t "$T" -i -r 150 "$W/ref.fa" > "$D/logs/index-$DS.log" 2>&1 || return 1
  echo "[$(stamp)] index: $(( $(date +%s) - t0 )) s"
  mkdir -p "$W/h"
  for s in $samples; do
    if exists "$OUT/halves/$DS/$s.json"; then
      get "$OUT/halves/$DS/$s.depth.tsv.gz" "$W/h/" && get "$OUT/halves/$DS/$s.halves.tsv.gz" "$W/h/" || return 1
    else
      t0=$(date +%s)
      if exists "$B/binner/reads/$site/${s}_1.fq.gz"; then  # a trimmed pair (E070)
        for r in 1 2; do [ -s "$W/${s}_$r.fq.gz" ] || get "$B/binner/reads/$site/${s}_$r.fq.gz" "$W/" || return 1; done
        "$sb" -t "$T" --use-index -r 150 -U -N -1 --st 1.0 -M 200 "$W/ref.fa" "$W/${s}_1.fq.gz" "$W/${s}_2.fq.gz" \
          2> "$W/h/$s.map.log" \
          | "$BD" depth sample --name "$s" --separator C --halves --out-prefix "$W/h/$s" --threads 4 \
          > "$W/h/$s.depth.log" 2>&1
        src=("${PIPESTATUS[@]}")
        rm -f "$W/${s}_1.fq.gz" "$W/${s}_2.fq.gz"
      else  # CAMI II: one interleaved file, copied first (streaming it broke once: job e072-val2)
        [ -s "$W/$s.fq.gz" ] || get "$B/binner/reads/$site/$s.fq.gz" "$W/" || get "$B/binner/reads/$site/$s.fq.gz" "$W/" \
          || { echo "no reads for $s"; return 1; }
        "$sb" -t "$T" --use-index -r 150 -p -U -N -1 --st 1.0 -M 200 "$W/ref.fa" "$W/$s.fq.gz" 2> "$W/h/$s.map.log" \
          | "$BD" depth sample --name "$s" --separator C --halves --out-prefix "$W/h/$s" --threads 4 \
          > "$W/h/$s.depth.log" 2>&1
        src=("${PIPESTATUS[@]}")
        rm -f "$W/$s.fq.gz"
      fi
      echo "[$(stamp)] halves $s: pipe ${src[*]} after $(( $(date +%s) - t0 )) s"
      [ "$(echo "${src[*]}" | tr -d ' 0')" = "" ] || { tail -n 5 "$W/h/$s.map.log" "$W/h/$s.depth.log"; return 1; }
      for f in depth.tsv.gz halves.tsv.gz json; do put "$W/h/$s.$f" "$OUT/halves/$DS/" || return 1; done
    fi
    depth_files="$depth_files $W/h/$s.depth.tsv.gz"; half_files="$half_files $W/h/$s.halves.tsv.gz"
  done
  "$BD" depth merge --out "$W/depth-$DS.tsv.gz" $depth_files || return 1
  "$BD" depth merge --halves --out "$D/$DS/halves.tsv.gz" $half_files || return 1
  "$PY" - "$D/$DS/depth-sam.tsv.gz" "$W/depth-$DS.tsv.gz" "$D/$DS/halves.tsv.gz" <<'PY' || return 1
import json, sys
import numpy as np
from binner.io import read_depth
card, new, halves = (read_depth(p) for p in sys.argv[1:4])
if card.contigs != new.contigs or card.samples != new.samples:  # report only: the halves matter
    print(json.dumps({"depth_layout_differs_from_card": True}))
    sys.exit(0)
diff = np.abs(card.values - new.values)
plain = [j for j, c in enumerate(new.samples) if not c.endswith("_asm_em")]
h = halves.values
# halves vs plain: bases add up, so (h1 x first + h2 x second) / length = plain depth
idx = {c: i for i, c in enumerate(halves.contigs)}
assert list(idx) == new.contigs, "halves and depth list different contigs"
print(json.dumps({"depth_max_abs_diff_vs_card": float(diff.max()),
                  "depth_rows_differing": int((diff.max(axis=1) > 1e-6).sum()),
                  "rows": len(new.contigs), "halves_columns": halves.samples[:4] + ["..."]}))
PY
  put "$W/depth-$DS.tsv.gz" "$OUT/depth/$DS.tsv.gz" && put "$D/$DS/halves.tsv.gz" "$DSB/halves.tsv.gz" || return 1
  rm -f "$W/ref.fa" "$W"/ref.fa.*
}

subhalves() {  # FROM: the rows of FROM's halves table for this dataset's contigs
  local from=$1
  if exists "$DSB/halves.tsv.gz"; then echo "[$(stamp)] subhalves $DS: in the bucket"; return 0; fi
  dataset contigs.fna.gz || return 1
  get "$B/binner/datasets/$from/halves.tsv.gz" "$W/from-halves.tsv.gz" || return 1
  "$PY" - "$D/$DS/contigs.fna.gz" "$W/from-halves.tsv.gz" "$D/$DS/halves.tsv.gz" <<'PY' || return 1
import gzip, sys
names = set()
with gzip.open(sys.argv[1], "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            names.add(line[1:].split()[0])
n = 0
with gzip.open(sys.argv[2], "rt") as fi, gzip.open(sys.argv[3], "wt") as fo:
    fo.write(fi.readline())
    for line in fi:
        if line.split("\t", 1)[0] in names:
            fo.write(line)
            n += 1
print(f"subhalves: {n} of {len(names)} contigs")
assert n == len(names)
PY
  put "$D/$DS/halves.tsv.gz" "$DSB/halves.tsv.gz"
}

refs() {
  [ -s "$D/refs.done" ] && return 0
  get "$B/binner/refs/semibin2-marker.hmm" "$D/" && pixi run binbench refs --from "$D/semibin2-marker.hmm" \
    > /dev/null && touch "$D/refs.done"
}

checkm2db() {  # E070's copy of CheckM2's database (Zenodo 14897628, v3), then CheckM2's own test
  local dir="$D/checkm2db" f
  pixi install --frozen -e checkm2 > /dev/null || return 1
  mkdir -p "$dir"
  f=$(gcloud storage ls "$B/binner/refs/checkm2/*.dmnd" 2> /dev/null | head -1)
  [ -n "$f" ] || { echo "no CheckM2 database in the bucket"; return 1; }
  [ -s "$dir/$(basename "$f")" ] || get "$f" "$dir/" || return 1
  CHECKM2DB="$dir/$(basename "$f")"; export CHECKM2DB
  echo "CheckM2 database: $CHECKM2DB, md5 $(md5sum "$CHECKM2DB" | cut -c1-32)"
  pixi run --frozen -e checkm2 checkm2 testrun --threads "$T" --database_path "$CHECKM2DB" \
    > "$D/logs/checkm2-testrun.log" 2>&1 || { tail -n 20 "$D/logs/checkm2-testrun.log"; return 1; }
  tail -n 3 "$D/logs/checkm2-testrun.log"
}

need_checkm2() {
  [ -n "${CHECKM2DB:-}" ] && [ -s "$CHECKM2DB" ] && return 0
  checkm2db > /dev/null || { echo "no CheckM2 database"; return 1; }
}

log_run() {  # label: its last run-log line and run folder -> binner/runs/E076/runs/LABEL/
  local label=$1 dest="$OUT/runs/$1" line="$D/logs/$1.jsonl" run_id
  "$PY" -c '
import json, sys
rows = [json.loads(x) for x in open(sys.argv[1])]
rows = [r for r in rows if r.get("label") == sys.argv[2] and r.get("dataset") == sys.argv[3]]
print(json.dumps(rows[-1], sort_keys=True))' "$RES/runs.jsonl" "$label" "$DS" > "$line" || return 1
  run_id=$(run_id_of "$label")
  if [ -s "$RUNS/$run_id/binner/embedding.npz" ]; then
    put "$RUNS/$run_id/binner/embedding.npz" "$OUT/emb/$label.npz" || return 1
    rm -f "$RUNS/$run_id/binner/embedding.npz"
  fi
  [ -d "$RUNS/$run_id" ] && { gcloud storage cp -r "$RUNS/$run_id" "$dest/" > /dev/null 2>&1 || return 1; }
  put "$line" "$dest/run.jsonl" || return 1
  "$PY" -c 'import json, sys; r = json.load(open(sys.argv[1])); m = r["metrics"]; s = r["binner_stats"]
f = s.get("features") or {}; tr = f.get("trainings") or {}
print(sys.argv[2], r["run_id"], "NC", m["nc"], "MQ", m["mq"], "Q", m["quality_sum"], "bins", m["bins_scored"],
      "binner_min", round(sum(s["seconds"].values()) / 60, 1),
      "features_min", round(s["seconds"].get("features", 0) / 60, 1),
      "train_s", [t.get("train_seconds") for t in tr.values()])' "$line" "$label"
}

fetch_run() {  # label: a logged run from the bucket into the run log
  local label=$1 dest="$OUT/runs/$1" run_id
  exists "$dest/run.jsonl" || return 1
  get "$dest/run.jsonl" "$D/logs/$label.jsonl" || return 1
  run_id=$(run_id_of "$label")
  grep -q "$run_id" "$RES/runs.jsonl" || cat "$D/logs/$label.jsonl" >> "$RES/runs.jsonl"
  echo "fetched $label ($run_id)"
}

run_v0() {  # config label [FROM: features binner/runs/E076/emb/FROM.npz]
  local config=$1 label=$2 from=${3:-} features before extra=()
  if fetch_run "$label"; then return 0; fi
  dataset contigs.fna.gz depth-sam.tsv.gz && refs && need_checkm2 || return 1
  if exists "$DSB/truth.tsv"; then dataset truth.tsv || return 1; fi  # cards with truth score by it
  if grep -q '^features: encoder' "configs/$config.yaml"; then dataset halves.tsv.gz || return 1; fi
  if grep -q '^taxonomy_' "configs/$config.yaml"; then  # the taxonomy mode reads the card's taxa file
    dataset taxonomy/metabuli-gtdb226-taxa.tsv.gz || return 1
  fi
  if [ -n "$from" ]; then
    features="$W/emb-$from.npz"
    [ -s "$features" ] || get "$OUT/emb/$from.npz" "$features" || { echo "no embedding $from"; return 1; }
    "$PY" -c 'import numpy as np, sys; z = np.load(sys.argv[1]); print("features", sys.argv[1], z["x"].shape, "members", int(z["members"]) if "members" in z.files else 1)' "$features"
    extra=(--features "$features")
  fi
  before=$(wc -l < "$RES/runs.jsonl")
  timeout "$(( $(left) - 5 ))m" pixi run binbench run --dataset "$DS" --config "configs/$config.yaml" \
    --label "$label" --threads "$T" "${extra[@]}" > "$D/logs/run-$label.log" 2>&1 \
    || { tail -n 20 "$D/logs/run-$label.log"; return 1; }
  [ "$(wc -l < "$RES/runs.jsonl")" -gt "$before" ] || return 1
  log_run "$label"
}

mix() {  # NAME SPEC: embeddings side by side (mix73.py) -> $OUT/emb/NAME.npz
  local name=$1 spec=$2 src path keep args=() i=0
  if exists "$OUT/emb/$name.npz"; then echo "mix $name: in the bucket"; return 0; fi
  IFS=+ read -ra parts <<< "$spec"
  for src in "${parts[@]}"; do
    path=${src%@*}; keep=""; [ "$path" != "$src" ] && keep="@${src#*@}"
    i=$((i + 1))
    [ -s "$W/mix-$i-$(basename "$path").npz" ] || get "$B/binner/runs/$path.npz" "$W/mix-$i-$(basename "$path").npz" \
      || { echo "mix $name: no $path"; return 1; }
    args+=("$W/mix-$i-$(basename "$path").npz$keep")
  done
  "$PY" experiments/E073-stronger-encoder/mix73.py "$W/emb-$name.npz" "${args[@]}" || return 1
  put "$W/emb-$name.npz" "$OUT/emb/$name.npz"
  rm -f "$W"/mix-*.npz
}

gate() {  # pass|fail LABEL MIN N: sets SKIP to N unless LABEL's NC is >= MIN (pass) or < MIN (fail)
  local mode=$1 label=$2 min=$3 n=$4 nc
  if [ ! -s "$D/logs/$label.jsonl" ]; then
    echo "gate: no run $label; skipping the next $n steps"; SKIP=$n; return 0
  fi
  nc=$(run_metric "$label" nc) || { SKIP=$n; return 1; }
  if { [ "$mode" = pass ] && [ "$nc" -ge "$min" ]; } || { [ "$mode" = fail ] && [ "$nc" -lt "$min" ]; }; then
    echo "gate $mode: $label NC $nc vs $min: the next $n steps run"; SKIP=0
  else
    echo "gate $mode: $label NC $nc vs $min: skipping the next $n steps"; SKIP=$n
  fi
}

cmp_gate() {  # A B N: SKIP=N unless A's NC >= B's
  local a=$1 b=$2 n=$3 na nb
  if [ ! -s "$D/logs/$a.jsonl" ] || [ ! -s "$D/logs/$b.jsonl" ]; then
    echo "cmp: no run $a or $b; skipping the next $n steps"; SKIP=$n; return 0
  fi
  na=$(run_metric "$a" nc) && nb=$(run_metric "$b" nc) || { SKIP=$n; return 1; }
  if [ "$na" -ge "$nb" ]; then echo "cmp: $a NC $na >= $b NC $nb: the next $n steps run"; SKIP=0
  else echo "cmp: $a NC $na < $b NC $nb: skipping the next $n steps"; SKIP=$n; fi
}

pre_eval() {  # LABEL NEW: LABEL's bins minus taxonomy-recruits.tsv, scored as run NEW
  local label=$1 new=$2 run_id dir before
  if exists "$OUT/runs/$new/run.jsonl"; then
    get "$OUT/runs/$new/run.jsonl" "$D/logs/$new.jsonl" && echo "fetched $new"; return 0
  fi
  [ -s "$D/logs/$label.jsonl" ] || { echo "pre: no run $label"; return 1; }
  run_id=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$label.jsonl")
  dir="$RUNS/$run_id/binner"
  [ -s "$dir/bins.tsv" ] || { echo "pre: no bins for $label ($dir)"; return 1; }
  "$PY" - "$dir/bins.tsv" "$dir/taxonomy-recruits.tsv" "$W/pre-$new.tsv" <<'PYEOF' || return 1
import csv, os, sys
added = set()
if os.path.exists(sys.argv[2]):
    with open(sys.argv[2]) as fh:
        added = {r["contig_id"] for r in csv.DictReader(fh, delimiter="\t")}
n = kept = 0
with open(sys.argv[1]) as fh, open(sys.argv[3], "w") as out:
    out.write(next(fh))
    for line in fh:
        n += 1
        if line.split("\t", 1)[0] not in added:
            out.write(line)
            kept += 1
print(f"pre: {n} binned contigs, {n - kept} added by the recruiter removed ({len(added)} listed)")
PYEOF
  before=$(wc -l < "$RES/runs.jsonl")
  timeout "$(( $(left) - 5 ))m" pixi run binbench eval --dataset "$DS" --bins "$W/pre-$new.tsv" \
    --label "$new" --threads "$T" > "$D/logs/eval-$new.log" 2>&1 || { tail -n 20 "$D/logs/eval-$new.log"; return 1; }
  [ "$(wc -l < "$RES/runs.jsonl")" -gt "$before" ] || return 1
  tail -n 1 "$RES/runs.jsonl" > "$D/logs/$new.jsonl"
  put "$D/logs/$new.jsonl" "$OUT/runs/$new/run.jsonl" || return 1
  "$PY" -c 'import json,sys; r=json.load(open(sys.argv[1])); m=r["metrics"]; print(sys.argv[2], r["run_id"], "NC", m["nc"], "MQ", m["mq"], "Q", m["quality_sum"])' "$D/logs/$new.jsonl" "$new"
}

run_metric() { "$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["metrics"][sys.argv[2]])' "$D/logs/$1.jsonl" "$2"; }

status=0
SKIP=0
for step in "$@"; do
  IFS=: read -r kind a b c <<< "$step"
  echo "[$(stamp)] step $step ($(left) min left)"
  if [ "$SKIP" -gt 0 ]; then SKIP=$((SKIP - 1)); echo "skipped by the gate: $step"; continue; fi
  [ "$(left)" -gt 10 ] || { echo "no time left for $step"; status=1; continue; }
  t0=$(date +%s)
  case "$kind" in
    ds) DS=$a; DSB="$B/binner/datasets/$DS"; echo "dataset $DS" ;;
    halves) halves "$a" ;;
    subhalves) subhalves "$a" ;;
    checkm2db) checkm2db ;;
    run) run_v0 "$a" "$b" ;;
    runf) run_v0 "$a" "$b" "$c" ;;
    mix) mix "$a" "$b" ;;
    pass|fail) gate "$kind" "$a" "$b" "$c" ;;
    cmp) cmp_gate "$a" "$b" "$c" ;;
    pre) pre_eval "$a" "$b" ;;
    *) echo "unknown step $step"; false ;;
  esac
  rc=$?
  echo "[$(stamp)] step $step exit $rc after $(( $(date +%s) - t0 )) s; $(tail -n 1 "$D/logs/memory.log" 2> /dev/null)"
  [ "$rc" -eq 0 ] || status=1
  sync_cache
  for f in "$D"/logs/*.log; do put "$f" "$OUT/jobs/$JOB/" > /dev/null 2>&1; done
done
exit $status
