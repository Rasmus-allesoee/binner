#!/usr/bin/env bash
# E071's probe on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): representations for
# v0 on three samples of the real gut cohort, scored with CheckM2.
#
# Usage: bash vm-e071.sh BUDGET_MIN STEP [STEP ...]
# Steps run in order; a finished step (its result in the bucket) is fetched or skipped, not
# repeated, and a failing step does not stop the others:
#   ds:ID               switch the dataset of the steps that follow (default DS3)
#   subset:S1,S2,..     prjna820119-megahit's contigs of those samples, their rows of the depth
#                       table (all columns) and of each split-depth file -> binner/datasets/DS3/
#   checkm2db           the CheckM2 database from the bucket (E070's copy), then `checkm2 testrun`
#   run:CONFIG:LABEL    `binbench run` on DS3 (CheckM2-scored) -> binner/runs/E071/runs/LABEL/
#   runf:CONFIG:LABEL[:NAME]  the same with --features: binner/runs/E071/NAME.npz (default
#                       sbemb, SemiBin2's embedding from the emb step)
#   enc:V1,V2           enc71.py (our encoder, the ml environment) on the dataset's samples (its
#                       split-depth files), at most 8 at once -> binner/runs/E071/enc2-V[-DS].npz
#   baseline:semibin2:LABEL  `binbench baseline` on DS3, then `binbench eval` of its bins (and
#                       LABEL-prerecluster); its per-sample models.pt -> binner/runs/E071/semibin2/
#   emb                 emb71.py: SemiBin2's embedding of the contigs it bins, from those models
#                       -> binner/runs/E071/sbemb.npz
#   split66:DATASET     E066's step: SemiBin2's split-contig depth of a CAMI real assembly
#   cand:LABEL          cand70.py on LABEL's candidate pool against E070's SemiBin2 NC bins of
#                       the subset's samples (binner/runs/E071/ref/) -> binner/runs/E071/cand/LABEL.json
# DS3 is prjna820119-megahit-s3. There is no truth: CheckM2 scores every binning.
set -uo pipefail
BUDGET_MIN="${1:?usage: vm-e071.sh BUDGET_MIN STEP [STEP ...]}"; shift
D="${BINNER_DATA:?}"; B="${BINNER_BUCKET:?}"; OUT="$B/binner/runs/E071"
E=experiments/E071-learned-representation; E70=experiments/E070-real-cohort
FULL=prjna820119-megahit; DS=prjna820119-megahit-s3
FULLB="$B/binner/datasets/$FULL"; DSB="$B/binner/datasets/$DS"
JOB="${BINNER_JOB_ID:-local}"
mkdir -p "$D/logs" "$D/work"
W="$D/work"
START=$(date +%s)
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
exists() { gcloud storage ls "$1" > /dev/null 2>&1; }
get() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }
put() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }
T=$(nproc)
echo "threads $T; $(free -g | awk 'NR==2 {print $2 " GB"}'); budget $BUDGET_MIN min"
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!
trap 'kill $SAMPLER 2> /dev/null' EXIT
pixi install --frozen -e default > /dev/null || { echo "FAIL: pixi install default"; exit 2; }
PY="$PWD/.pixi/envs/default/bin/python"
RES="$D/results"; RUNS="$D/runs"
mkdir -p "$RES" "$RUNS/cache"
export BINNER_RESULTS="$RES" BINNER_RUNS="$RUNS" NUMBA_CACHE_DIR="$D/numba"
[ -s "$RES/runs.jsonl" ] || cp results/runs.jsonl "$RES/runs.jsonl"

run_id_of() { "$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$1.jsonl"; }

dataset() {  # DS3's files (paths below it, folders kept), from the bucket into $D/$DS/
  local f
  for f in "$@"; do
    mkdir -p "$(dirname "$D/$DS/$f")"
    [ -s "$D/$DS/$f" ] || get "$DSB/$f" "$D/$DS/$f" || return 1
  done
}

subset() {  # samples(comma)
  local f s
  if exists "$DSB/done"; then echo "[$(stamp)] subset: in the bucket"; return 0; fi
  mkdir -p "$W/full/split_depth" "$D/$DS/split_depth"
  get "$FULLB/contigs.fna.gz" "$W/full/" && get "$FULLB/depth-sam.tsv.gz" "$W/full/" || return 1
  gcloud storage cp "$FULLB/split_depth/*.tsv.gz" "$W/full/split_depth/" > /dev/null 2>&1 || return 1
  "$PY" - "$W/full" "$D/$DS" "$1" <<'PY' || return 1
import gzip, json, re, sys
from pathlib import Path
src, dst, samples = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3].split(",")
prefixes = tuple(f"{s}C" for s in samples)
counts = {}
with gzip.open(src / "contigs.fna.gz", "rt") as fi, gzip.open(dst / "contigs.fna.gz", "wt") as fo:
    keep, n = False, 0
    for line in fi:
        if line.startswith(">"):
            keep = line[1:].startswith(prefixes)
            n += keep
        if keep:
            fo.write(line)
counts["contigs"] = n
def rows(a, b, header):
    n = 0
    with gzip.open(a, "rt") as fi, gzip.open(b, "wt") as fo:
        if header:
            fo.write(fi.readline())
        for line in fi:
            if line.startswith(prefixes):
                fo.write(line)
                n += 1
    return n
counts["depth_rows"] = rows(src / "depth-sam.tsv.gz", dst / "depth-sam.tsv.gz", True)
for f in sorted((src / "split_depth").glob("*.tsv.gz")):
    with gzip.open(f, "rt") as fi:
        first = fi.readline()
    header = re.match(r"^D[0-9]+C", first) is None  # strobealign --aemb writes no header
    counts[f"split_{f.name}"] = rows(f, dst / "split_depth" / f.name, header)
print(json.dumps(counts))
json.dump(counts, open(dst / "subset.json", "w"))
PY
  for f in contigs.fna.gz depth-sam.tsv.gz subset.json; do put "$D/$DS/$f" "$DSB/$f" || return 1; done
  for f in "$D/$DS"/split_depth/*.tsv.gz; do put "$f" "$DSB/split_depth/" || return 1; done
  echo done > "$W/done"; put "$W/done" "$DSB/done" || return 1
  rm -rf "$W/full"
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

log_run() {  # label: its last run-log line and run folder -> binner/runs/E071/runs/LABEL/
  local label=$1 dest="$OUT/runs/$1" line="$D/logs/$1.jsonl" run_id
  "$PY" -c '
import json, sys
rows = [json.loads(x) for x in open(sys.argv[1])]
rows = [r for r in rows if r.get("label") == sys.argv[2] and r.get("dataset") == sys.argv[3]]
print(json.dumps(rows[-1], sort_keys=True))' "$RES/runs.jsonl" "$label" "$DS" > "$line" || return 1
  run_id=$(run_id_of "$label")
  [ -d "$RUNS/$run_id" ] && { gcloud storage cp -r "$RUNS/$run_id" "$dest/" > /dev/null 2>&1 || return 1; }
  put "$line" "$dest/run.jsonl" || return 1
  "$PY" -c 'import json, sys; r = json.load(open(sys.argv[1])); m = r["metrics"]
print(sys.argv[2], r["run_id"], "NC", m["nc"], "MQ", m["mq"], "Q", m["quality_sum"], "bins", m["bins_scored"])' "$line" "$label"
}

fetch_run() {  # label: a logged run from the bucket into the run log and runs folder
  local label=$1 dest="$OUT/runs/$1" run_id
  exists "$dest/run.jsonl" || return 1
  get "$dest/run.jsonl" "$D/logs/$label.jsonl" || return 1
  run_id=$(run_id_of "$label")
  [ -d "$RUNS/$run_id" ] || gcloud storage cp -r "$dest/$run_id" "$RUNS/" > /dev/null 2>&1
  grep -q "$run_id" "$RES/runs.jsonl" || cat "$D/logs/$label.jsonl" >> "$RES/runs.jsonl"
  echo "fetched $label ($run_id)"
}

run_v0() {  # config label [features name: binner/runs/E071/NAME.npz]
  local config=$1 label=$2 name=${3:-} features before extra=()
  if fetch_run "$label"; then return 0; fi
  dataset contigs.fna.gz depth-sam.tsv.gz && refs && need_checkm2 || return 1
  if exists "$DSB/truth.tsv"; then dataset truth.tsv || return 1; fi  # cards with truth score by it
  if [ -n "$name" ]; then
    features="$W/$name.npz"
    [ -s "$features" ] || get "$OUT/$name.npz" "$features" || { echo "no features file $name"; return 1; }
    extra=(--features "$features")
  fi
  before=$(wc -l < "$RES/runs.jsonl")
  timeout "$(( $(left) - 5 ))m" pixi run binbench run --dataset "$DS" --config "configs/$config.yaml" \
    --label "$label" --threads "$T" "${extra[@]}" > "$D/logs/run-$label.log" 2>&1 \
    || { tail -n 20 "$D/logs/run-$label.log"; return 1; }
  [ "$(wc -l < "$RES/runs.jsonl")" -gt "$before" ] || return 1
  log_run "$label"
}

baseline() {  # tool label (SemiBin2: its models are kept)
  local tool=$1 label=$2 out="$D/out/$1" kind m
  if fetch_run "$label"; then return 0; fi
  dataset contigs.fna.gz depth-sam.tsv.gz && need_checkm2 || return 1
  if [ "$tool" = semibin2 ]; then
    mkdir -p "$D/$DS/split_depth"
    gcloud storage cp "$DSB/split_depth/*.tsv.gz" "$D/$DS/split_depth/" > /dev/null 2>&1 || return 1
  fi
  pixi install --frozen -e "$tool" > /dev/null || return 1
  rm -rf "$out"
  timeout "$(( $(left) - 20 ))m" pixi run binbench baseline --tool "$tool" --dataset "$DS" --out "$out" \
    --threads "$T" > "$D/logs/baseline-$tool.log" 2>&1 || { tail -n 20 "$D/logs/baseline-$tool.log"; return 1; }
  for kind in "" _prerecluster; do
    [ -s "$out/bins$kind.tsv" ] || continue
    pixi run binbench eval --dataset "$DS" --bins "$out/bins$kind.tsv" --tool-meta "$out/baseline.json" \
      --label "$label${kind//_/-}" --threads "$T" > "$D/logs/eval-$label$kind.log" 2>&1 \
      || { tail -n 20 "$D/logs/eval-$label$kind.log"; return 1; }
    log_run "$label${kind//_/-}" || return 1
    put "$out/bins$kind.tsv" "$OUT/runs/$label${kind//_/-}/bins.tsv" || return 1
  done
  put "$out/baseline.json" "$OUT/runs/$label/baseline.json"
  if [ "$tool" = semibin2 ]; then
    for m in "$out"/tool/semibin2/samples/*/model.pt; do
      put "$m" "$OUT/semibin2/$(basename "$(dirname "$m")")/model.pt" || return 1
    done
  fi
}

emb() {  # SemiBin2's embedding of the contigs it binned (its kept models and data.csv)
  local samples="$D/out/semibin2/tool/semibin2/samples"
  if exists "$OUT/sbemb.npz"; then echo "[$(stamp)] emb: in the bucket"; return 0; fi
  [ -d "$samples" ] || { echo "no SemiBin2 output on this disk ($samples)"; return 1; }
  pixi run --frozen -e semibin2 python "$E/emb71.py" "$samples" C "$W/sbemb.npz" \
    > "$D/logs/emb.log" 2>&1 || { tail -n 20 "$D/logs/emb.log"; return 1; }
  cat "$D/logs/emb.log"
  put "$W/sbemb.npz" "$OUT/sbemb.npz"
}

enc() {  # variants(comma): our encoder on the current dataset, every (variant, sample) at once
  # (at most 8 trainings together); outputs binner/runs/E071/enc2-V[-DS].npz (no suffix for DS3)
  local v s n=0 per pids=() samples suf="" rc=0 running=0
  [ "$DS" = prjna820119-megahit-s3 ] || suf="-$DS"
  dataset contigs.fna.gz || return 1
  mkdir -p "$D/$DS/split_depth" "$W/enc"
  ls "$D/$DS"/split_depth/*.tsv.gz > /dev/null 2>&1 || gcloud storage cp "$DSB/split_depth/*.tsv.gz" \
    "$D/$DS/split_depth/" > /dev/null 2>&1 || return 1
  samples=$(cd "$D/$DS/split_depth" && ls *.tsv.gz | sed 's/\.tsv\.gz$//' | tr '\n' ' ')
  pixi install --frozen -e ml > /dev/null || return 1
  for v in ${1//,/ }; do exists "$OUT/enc2-$v$suf.npz" || n=$(( n + $(echo $samples | wc -w) )); done
  [ "$n" -gt 0 ] || { echo "[$(stamp)] enc $1 $DS: in the bucket"; return 0; }
  [ "$n" -le 8 ] || n=8
  per=$(( T / n > 1 ? T / n : 1 ))
  echo "[$(stamp)] enc $1 on $DS: samples $samples; $per threads each, at most $n at once"
  for v in ${1//,/ }; do
    exists "$OUT/enc2-$v$suf.npz" && continue
    for s in $samples; do
      if [ "$running" -ge "$n" ]; then wait -n || rc=1; running=$(( running - 1 )); fi
      timeout "$(( $(left) - 10 ))m" pixi run --frozen -e ml python "$E/enc71.py" "$D/$DS/contigs.fna.gz" \
        "$D/$DS/split_depth" "$W/enc/$v$suf-$s.npz" --variant "$v" --samples "$s" --threads "$per" \
        > "$D/logs/enc-$v$suf-$s.log" 2>&1 &
      running=$(( running + 1 ))
    done
  done
  while [ "$running" -gt 0 ]; do wait -n || rc=1; running=$(( running - 1 )); done
  [ "$rc" -eq 0 ] || { tail -n 5 "$D"/logs/enc-*.log; return 1; }
  for v in ${1//,/ }; do
    exists "$OUT/enc2-$v$suf.npz" && continue
    "$PY" - "$W/enc" "$v$suf" "$W/enc2-$v$suf.npz" $samples <<'PY' || return 1
import json, sys
import numpy as np
d, v, out, samples = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
parts = [np.load(f"{d}/{v}-{s}.npz") for s in samples]
np.savez(out, ids=np.concatenate([p["ids"] for p in parts]), x=np.vstack([p["x"] for p in parts]))
reports = [json.load(open(f"{d}/{v}-{s}.npz.json")) for s in samples]
merged = {"variant": v, "columns": reports[0]["columns"], "samples": {}}
for r in reports:
    merged["samples"].update(r["samples"])
json.dump(merged, open(out + ".json", "w"), indent=1)
print(v, json.dumps({s: r["train_seconds"] for s, r in merged["samples"].items()}))
PY
    put "$W/enc2-$v$suf.npz" "$OUT/enc2-$v$suf.npz" && put "$W/enc2-$v$suf.npz.json" "$OUT/enc2-$v$suf.json" || return 1
  done
}

cand() {  # label: cand70.py on its pool against E070's SemiBin2 NC bins of the subset's samples
  local label=$1 run_our bins_our
  if exists "$OUT/cand/$label.json"; then echo "[$(stamp)] cand $label: in the bucket"; return 0; fi
  dataset contigs.fna.gz && need_checkm2 || return 1
  fetch_run "$label" > /dev/null || { echo "no logged $label"; return 1; }
  [ -s "$W/ref/bins.tsv" ] || { mkdir -p "$W/ref"; get "$OUT/ref/bins.tsv" "$W/ref/" && get "$OUT/ref/metrics.json" "$W/ref/" || return 1; }
  run_our=$(run_id_of "$label")
  bins_our="$RUNS/$run_our/binner/bins.tsv"
  "$PY" "$E70/cand70.py" "$D/$DS/contigs.fna.gz" "$RUNS/$run_our/binner/candidates.npz" "$W/ref/bins.tsv" \
    "$W/ref/metrics.json" "$bins_our" "$RUNS/$run_our/metrics.json" "$T" "$W/cand-$label.json" \
    > "$D/logs/cand-$label.log" 2>&1 || { tail -n 20 "$D/logs/cand-$label.log"; return 1; }
  tail -n 8 "$D/logs/cand-$label.log"
  put "$W/cand-$label.json" "$OUT/cand/$label.json"
}

status=0
for step in "$@"; do
  IFS=: read -r kind a b c <<< "$step"
  echo "[$(stamp)] step $step ($(left) min left)"
  t0=$(date +%s)
  case "$kind" in
    ds) DS=$a; DSB="$B/binner/datasets/$DS"; echo "dataset $DS" ;;
    subset) subset "$a" ;;
    checkm2db) checkm2db ;;
    run) run_v0 "$a" "$b" ;;
    runf) run_v0 "$a" "$b" "${c:-sbemb}" ;;
    enc) enc "$a" ;;
    split66) bash experiments/E066-real-assemblies/vm-e066.sh "$(left)" "split:$a" ;;
    baseline) baseline "$a" "$b" ;;
    emb) emb ;;
    cand) cand "$a" ;;
    *) echo "unknown step $step"; false ;;
  esac
  rc=$?
  echo "[$(stamp)] step $step exit $rc after $(( $(date +%s) - t0 )) s; $(tail -n 1 "$D/logs/memory.log" 2> /dev/null)"
  [ "$rc" -eq 0 ] || status=1
  for f in "$D"/logs/*.log; do put "$f" "$OUT/jobs/$JOB/" > /dev/null 2>&1; done
done
exit $status
