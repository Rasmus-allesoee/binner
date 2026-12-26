#!/usr/bin/env bash
# E077's validation on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): the default
# with reassembly (configs/e077-reasm-s20.yaml: new seeds) on the cohort, the six new people and
# Oral real. Each run's bins-assembled.tsv (the same run before reassembly) is scored as its
# paired default. E076's vm-e076.sh with its own output folder, a reads step and a pre step.
#
# Usage: bash vm-e077v.sh BUDGET_MIN STEP [STEP ...]
# Steps run in order; a finished step (its result in the bucket) is fetched or skipped, not
# repeated, and a failing step does not stop the others:
#   ds:ID               switch the dataset of the steps that follow
#   reads:SITE          every sample of the dataset's depth table: its reads (binner/reads/SITE/:
#                       S_1/S_2.fq.gz, or S.fq.gz interleaved) to $BINNER_DATA/reads/, and a reads
#                       table for `binbench run --reads`
#   rmreads             delete the dataset's local reads
#   checkm2db           the CheckM2 database from the bucket (E070's copy), then its own test
#   run:CONFIG:LABEL    `binbench run` on the dataset (CheckM2, or truth with the gold-standard
#                       contigs labelling rebuilt contigs) -> binner/runs/E077/runs/LABEL/; with a
#                       reassemble config the reads table goes with it
#   pre:LABEL:NEW       run LABEL's bins-assembled.tsv (the binning before reassembly), scored by
#                       `binbench eval` as run NEW -> binner/runs/E077/runs/NEW/run.jsonl
#   skip:LABEL:NEW      LABEL's bins under speed round 1's skip rule (sim77.py), scored as NEW
#   kprobe:LABEL:SAMPLES speed round 2's probe (kprobe77.py) on LABEL's bins before reassembly
#                       for SAMPLES (comma-separated, cohort reads); configs from KPROBE_CONFIGS
# E077_CACHE (default cache-val) names the stage cache's folder in binner/runs/E077/;
# E077_CACHE_EXTRA, another job's cache folder restored as well (read only).
set -uo pipefail
BUDGET_MIN="${1:?usage: vm-e072.sh BUDGET_MIN STEP [STEP ...]}"; shift
D="${BINNER_DATA:?}"; B="${BINNER_BUCKET:?}"; OUT="$B/binner/runs/E077"
DS=prjna820119-megahit; DSB="$B/binner/datasets/$DS"
JOB="${BINNER_JOB_ID:-local}"
mkdir -p "$D/logs" "$D/work"
W="$D/work"
START=$(date +%s)
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
exists() { gcloud storage ls "$1" > /dev/null 2>&1; }
get() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }
put() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }

echo "[$(stamp)] E077 validation job $JOB on $(hostname): $*"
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
# E072's marker tables first (no encoder trainings: new seeds), then E077's own cache.
CACHE_NAME="${E077_CACHE:-cache-val}"
[[ "$CACHE_NAME" =~ ^cache[a-z0-9-]*$ ]] || { echo "FAIL: E077_CACHE must start with cache"; exit 2; }
gcloud storage rsync -r -x '.*checkm2/work-.*|encoder-.*' "$B/binner/runs/E072/cache" "$CACHE_DIR" > /dev/null 2>&1
gcloud storage rsync -r "$OUT/$CACHE_NAME" "$CACHE_DIR" > /dev/null 2>&1
if [ -n "${E077_CACHE_EXTRA:-}" ]; then  # another job's cache too (its CheckM2 rows), read only
  [[ "$E077_CACHE_EXTRA" =~ ^cache[a-z0-9-]*$ ]] || { echo "FAIL: E077_CACHE_EXTRA must start with cache"; exit 2; }
  gcloud storage rsync -r -x 'encoder-.*' "$OUT/$E077_CACHE_EXTRA" "$CACHE_DIR" > /dev/null 2>&1
  echo "[$(stamp)] also restored $E077_CACHE_EXTRA"
fi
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
  [ -n "${E077_SAMPLES:-}" ] && samples="$E077_SAMPLES"  # kprobe: only the samples it needs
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

reads_step() {  # SITE: the dataset's samples' reads to $D/reads/$DS/ and a reads table
  local site=$1 s r dir="$D/reads/$DS" table="$D/reads/$DS.tsv" samples
  mkdir -p "$dir"
  dataset depth-sam.tsv.gz || return 1
  samples=$(gzip -dc "$D/$DS/depth-sam.tsv.gz" | head -1 | tr '\t' '\n' | tail -n +2 | grep -v '_asm_em$' | tr '\n' ' ')
  [ -n "${E077_SAMPLES:-}" ] && samples="$E077_SAMPLES"  # kprobe: only the samples it needs
  : > "$table.partial"
  for s in $samples; do
    if exists "$B/binner/reads/$site/${s}_1.fq.gz"; then
      for r in 1 2; do
        [ -s "$dir/${s}_$r.fq.gz" ] || get "$B/binner/reads/$site/${s}_$r.fq.gz" "$dir/" \
          || get "$B/binner/reads/$site/${s}_$r.fq.gz" "$dir/" || return 1
      done
      printf '%s\t%s\t%s\n' "$s" "$dir/${s}_1.fq.gz" "$dir/${s}_2.fq.gz" >> "$table.partial"
    else
      [ -s "$dir/$s.fq.gz" ] || get "$B/binner/reads/$site/$s.fq.gz" "$dir/" \
        || get "$B/binner/reads/$site/$s.fq.gz" "$dir/" || { echo "no reads for $s"; return 1; }
      printf '%s\t%s\n' "$s" "$dir/$s.fq.gz" >> "$table.partial"
    fi
  done
  mv "$table.partial" "$table"
  echo "reads $DS: $(wc -l < "$table") samples, $(du -sh "$dir" | cut -f1)"
}

rmreads() { rm -rf "$D/reads/$DS" "$D/reads/$DS.tsv"; echo "removed the reads of $DS"; }

gold() {  # the gold-standard contigs and truth a card names (relative paths), for relabelling
  "$PY" - "$DS" <<'PY' > "$W/gold.txt" || return 1
import sys
from binbench.datasets import load_registry
ds = load_registry()[sys.argv[1]]
for key in ("gold_contigs", "gold_truth"):
    if key in ds.files:
        print(ds.files[key])
PY
  local f rel
  while read -r rel; do
    f="$D/$DS/$rel"
    mkdir -p "$(dirname "$f")"
    # a path like ../cami2-oral/x is the bucket's binner/datasets/cami2-oral/x
    [ -s "$f" ] || get "$B/binner/datasets/$(realpath -m --relative-to="$D" "$f")" "$f" || return 1
    echo "gold file $(realpath -m "$f"): $(du -h "$f" | cut -f1)"
  done < "$W/gold.txt"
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

log_run() {  # label: its last run-log line and run folder -> binner/runs/E077/runs/LABEL/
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

run_v0() {  # config label [FROM: features binner/runs/E077/emb/FROM.npz]
  local config=$1 label=$2 from=${3:-} features before extra=()
  if fetch_run "$label"; then return 0; fi
  dataset contigs.fna.gz depth-sam.tsv.gz && refs && need_checkm2 || return 1
  if exists "$DSB/truth.tsv"; then dataset truth.tsv || return 1; fi  # cards with truth score by it
  if grep -q '^features: encoder' "configs/$config.yaml"; then dataset halves.tsv.gz || return 1; fi
  if grep -q '^reassemble: own' "configs/$config.yaml"; then  # E077: the reads table, and for
    [ -s "$D/reads/$DS.tsv" ] || { echo "no reads table for $DS: run the reads step"; return 1; }
    extra+=(--reads "$D/reads/$DS.tsv")  # truth cards the gold standard that labels rebuilt contigs
    if exists "$DSB/truth.tsv"; then gold || return 1; fi
  fi
  if grep -q '^taxonomy_' "configs/$config.yaml"; then  # the taxonomy mode reads the card's taxa file
    dataset taxonomy/metabuli-gtdb226-taxa.tsv.gz || return 1
  fi
  if [ -n "$from" ]; then
    features="$W/emb-$from.npz"
    [ -s "$features" ] || get "$OUT/emb/$from.npz" "$features" || { echo "no embedding $from"; return 1; }
    "$PY" -c 'import numpy as np, sys; z = np.load(sys.argv[1]); print("features", sys.argv[1], z["x"].shape, "members", int(z["members"]) if "members" in z.files else 1)' "$features"
    extra+=(--features "$features")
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

pre_eval() {  # LABEL NEW: LABEL's bins-assembled.tsv (before reassembly), scored as run NEW
  local label=$1 new=$2 run_id dir before
  if exists "$OUT/runs/$new/run.jsonl"; then
    get "$OUT/runs/$new/run.jsonl" "$D/logs/$new.jsonl" && echo "fetched $new"; return 0
  fi
  [ -s "$D/logs/$label.jsonl" ] || fetch_run "$label" || { echo "pre: no run $label"; return 1; }
  dataset contigs.fna.gz || return 1
  if exists "$DSB/truth.tsv"; then dataset truth.tsv || return 1; else need_checkm2 || return 1; fi
  run_id=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$label.jsonl")
  dir="$RUNS/$run_id/binner"
  if [ ! -s "$dir/bins-assembled.tsv" ]; then  # a fetched run: its folder from the bucket
    mkdir -p "$dir"; get "$OUT/runs/$label/$run_id/binner/bins-assembled.tsv" "$dir/" \
      || { echo "pre: no bins-assembled.tsv for $label"; return 1; }
  fi
  before=$(wc -l < "$RES/runs.jsonl")
  timeout "$(( $(left) - 5 ))m" pixi run binbench eval --dataset "$DS" --bins "$dir/bins-assembled.tsv" \
    --label "$new" --threads "$T" > "$D/logs/eval-$new.log" 2>&1 || { tail -n 20 "$D/logs/eval-$new.log"; return 1; }
  [ "$(wc -l < "$RES/runs.jsonl")" -gt "$before" ] || return 1
  tail -n 1 "$RES/runs.jsonl" > "$D/logs/$new.jsonl"
  put_eval "$new"
}

put_eval() {  # NEW: an eval's run-log line and its per-bin rows (metrics.json) to the bucket
  local new=$1 rid
  rid=$(run_id_of "$new") || return 1
  put "$D/logs/$new.jsonl" "$OUT/runs/$new/run.jsonl" || return 1
  if [ -s "$RUNS/$rid/metrics.json" ]; then put "$RUNS/$rid/metrics.json" "$OUT/runs/$new/metrics.json"; fi
  "$PY" -c 'import json,sys; r=json.load(open(sys.argv[1])); m=r["metrics"]; print(sys.argv[2], r["run_id"], "NC", m["nc"], "MQ", m["mq"], "Q", m["quality_sum"], "purity", m.get("bp_weighted_purity"))' "$D/logs/$new.jsonl" "$new"
}

skip_eval() {  # LABEL NEW: LABEL's bins under speed round 1's skip rule (sim77.py), scored as NEW
  local label=$1 new=$2 run_id dir src f before
  if exists "$OUT/runs/$new/run.jsonl"; then
    get "$OUT/runs/$new/run.jsonl" "$D/logs/$new.jsonl" && echo "fetched $new"; return 0
  fi
  [ -s "$D/logs/$label.jsonl" ] || fetch_run "$label" || { echo "skip: no run $label"; return 1; }
  dataset contigs.fna.gz || return 1
  if exists "$DSB/truth.tsv"; then { dataset truth.tsv && gold; } || return 1
  else need_checkm2 || return 1; fi
  run_id=$(run_id_of "$label"); dir="$RUNS/$run_id/binner"; src="$OUT/runs/$label/$run_id/binner"
  mkdir -p "$dir"
  for f in bins.tsv bins-assembled.tsv reassemble.json reassembled.fna; do
    [ -s "$dir/$f" ] || get "$src/$f" "$dir/$f" || { echo "skip: no $f for $label"; return 1; }
  done
  "$PY" experiments/E077-reassembly/sim77.py --write "$dir" "$dir/bins-skip.tsv" || return 1
  before=$(wc -l < "$RES/runs.jsonl")
  timeout "$(( $(left) - 5 ))m" pixi run binbench eval --dataset "$DS" --bins "$dir/bins-skip.tsv" \
    --extra-contigs "$dir/reassembled.fna" --label "$new" --threads "$T" > "$D/logs/eval-$new.log" 2>&1 \
    || { tail -n 20 "$D/logs/eval-$new.log"; return 1; }
  [ "$(wc -l < "$RES/runs.jsonl")" -gt "$before" ] || return 1
  tail -n 1 "$RES/runs.jsonl" > "$D/logs/$new.jsonl"
  put_eval "$new"
}

kprobe_step() {  # LABEL SAMPLES: speed round 2's probe (kprobe77.py) on LABEL's bins before
  # reassembly, for SAMPLES (comma-separated); each config's bins scored as E077-kprobe-<X>-s20
  local label=$1 samples=$2 run_id dir f x new before rc
  [ -s "$D/logs/$label.jsonl" ] || fetch_run "$label" || { echo "kprobe: no run $label"; return 1; }
  dataset contigs.fna.gz || return 1
  refs && need_checkm2 || return 1
  run_id=$(run_id_of "$label"); dir="$RUNS/$run_id/binner"; mkdir -p "$dir"
  [ -s "$dir/bins-assembled.tsv" ] || get "$OUT/runs/$label/$run_id/binner/bins-assembled.tsv" "$dir/" \
    || { echo "kprobe: no bins-assembled.tsv for $label"; return 1; }
  E077_SAMPLES="${samples//,/ }" reads_step prjna820119 || return 1
  rm -rf "$W/kprobe" "$D/kprobe"
  timeout "$(( $(left) - 45 ))m" pixi run python experiments/E077-reassembly/kprobe77.py \
    --contigs "$D/$DS/contigs.fna.gz" --bins "$dir/bins-assembled.tsv" --reads "$D/reads/$DS.tsv" \
    --samples "$samples" --separator C --seed 20 --threads "$T" --work "$W/kprobe" --out "$D/kprobe" \
    --configs ${KPROBE_CONFIGS:-A=auto:100 B=21,77:100 D=21,77:50} > "$D/logs/kprobe.log" 2>&1
  rc=$?
  grep -vE '^[0-9]+ done:' "$D/logs/kprobe.log" | tail -n 12
  [ -s "$D/kprobe/probe.json" ] || { echo "kprobe: no probe.json (exit $rc)"; return 1; }
  put "$D/kprobe/probe.json" "$OUT/runs/E077-kprobe/probe.json"
  put "$D/logs/kprobe.log" "$OUT/runs/E077-kprobe/kprobe.log"
  rm -rf "$W/kprobe" "$D/reads/$DS"
  for f in "$D"/kprobe/bins-*.tsv; do
    x=$(basename "$f" .tsv); x=${x#bins-}; new="E077-kprobe-$x-s20"
    before=$(wc -l < "$RES/runs.jsonl")
    timeout "$(( $(left) - 5 ))m" pixi run binbench eval --dataset "$DS" --bins "$f" \
      --extra-contigs "$D/kprobe/rebuilt-$x.fna" --label "$new" --threads "$T" > "$D/logs/eval-$new.log" 2>&1 \
      || { tail -n 20 "$D/logs/eval-$new.log"; return 1; }
    [ "$(wc -l < "$RES/runs.jsonl")" -gt "$before" ] || return 1
    tail -n 1 "$RES/runs.jsonl" > "$D/logs/$new.jsonl"
    put_eval "$new"
  done
  return $rc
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
    reads) reads_step "$a" ;;
    rmreads) rmreads ;;
    checkm2db) checkm2db ;;
    run) run_v0 "$a" "$b" ;;
    pre) pre_eval "$a" "$b" ;;
    skip) skip_eval "$a" "$b" ;;
    kprobe) kprobe_step "$a" "$b" ;;
    *) echo "unknown step $step"; false ;;
  esac
  rc=$?
  echo "[$(stamp)] step $step exit $rc after $(( $(date +%s) - t0 )) s; $(tail -n 1 "$D/logs/memory.log" 2> /dev/null)"
  [ "$rc" -eq 0 ] || status=1
  sync_cache
  for f in "$D"/logs/*.log; do put "$f" "$OUT/jobs/$JOB/" > /dev/null 2>&1; done
done
exit $status
