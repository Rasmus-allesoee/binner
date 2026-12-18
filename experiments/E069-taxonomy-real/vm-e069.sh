#!/usr/bin/env bash
# E069 on a VM (scripts/gcp.sh run --spot ...): the taxonomy mode on real assemblies.
#
# Usage: bash vm-e069.sh BUDGET_MIN STEP [STEP ...]
# Steps run in order; a finished step (its result in the bucket) is fetched, not repeated, and a
# failing step does not stop the others:
#   run:DATASET:CONFIG:LABEL[:TAXA]   `binbench run` with the dataset's depth-sam.tsv.gz (and,
#                        with TAXA, `--taxonomy` with that file: a path under binner/ in the
#                        bucket); the run folder and its run-log line -> binner/runs/E069/runs/
#                        DATASET/LABEL/
#   metabuli:DB:DS[,DS...]   Metabuli 1.2.0 with the prebuilt database DB (gtdb226, hrom) on every
#                        contig >= 500 bp (the product's read floor) of each dataset; the
#                        database is fetched once into the job disk and never kept. Output,
#                        per dataset, to binner/datasets/DS/taxonomy/: metabuli-DB-
#                        classifications.tsv.gz, metabuli-DB-report.tsv and the taxa file
#                        metabuli-DB-taxa.tsv.gz (`binner taxa --metabuli`).
#   (metabuli takes an optional third field: the minimum contig length, default 500)
#   split:DATASET:BINS:TAXA:RANK:LABEL   split69.py on a logged binning (paths under binner/),
#                        then `binbench eval` of the input (LABEL-base) and of the split (LABEL)
#   embed:DATASET:SAMPLES(S6,..):NAME   DNABERT-S embeddings (dnabert69.py, the model from
#                        binner/models/dnabert-s/) of the samples' contigs >= 1 kb, at most two
#                        2-kb windows each -> binner/runs/E069/embed/NAME.npz
# No truth is read except by the harness's scoring. Logs to binner/runs/E069/jobs/JOB/.
set -uo pipefail
BUDGET_MIN="${1:?usage: vm-e069.sh BUDGET_MIN STEP [STEP ...]}"; shift
D="${BINNER_DATA:?}"; B="${BINNER_BUCKET:?}"; OUT="$B/binner/runs/E069"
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

dataset() {  # dataset id, files...: fetch a dataset's files into $D/<id>/
  local ds=$1 f; shift
  mkdir -p "$D/$ds"
  for f in "$@"; do
    [ -s "$D/$ds/$f" ] || get "$B/binner/datasets/$ds/$f" "$D/$ds/" || return 1
  done
}

refs() {
  [ -s "$D/refs.done" ] && return 0
  get "$B/binner/refs/semibin2-marker.hmm" "$D/" && pixi run binbench refs --from "$D/semibin2-marker.hmm" \
    > /dev/null && touch "$D/refs.done"
}

log_run() {  # dataset label dest: the label's last run-log line and its run folder, uploaded
  local ds=$1 label=$2 dest=$3 line="$D/logs/$2-$1.jsonl" run_id
  "$PY" -c '
import json, sys
rows = [json.loads(x) for x in open(sys.argv[1])]
rows = [r for r in rows if r.get("label") == sys.argv[2] and r.get("dataset") == sys.argv[3]]
print(json.dumps(rows[-1], sort_keys=True))' "$RES/runs.jsonl" "$label" "$ds" > "$line" || return 1
  run_id=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$line")
  [ -d "$RUNS/$run_id" ] && { gcloud storage cp -r "$RUNS/$run_id" "$dest/" > /dev/null 2>&1 || return 1; }
  put "$line" "$dest/run.jsonl" || return 1
  echo "$label on $ds: $run_id $(grep -o '"nc": [0-9]*\|"quality_sum": [0-9.]*\|"mq": [0-9]*' "$line" | head -3 | tr '\n' ' ')"
}

run_v0() {  # dataset config label [taxa path under binner/]
  local ds=$1 config=$2 label=$3 taxa=${4:-} dest="$OUT/runs/$1/$3" before depth=depth-sam.tsv.gz extra=()
  if exists "$dest/run.jsonl"; then echo "[$(stamp)] $label on $ds: in the bucket"; return 0; fi
  dataset "$ds" contigs.fna.gz truth.tsv "$depth" && refs || return 1
  if [ -n "$taxa" ]; then
    get "$B/binner/$taxa" "$W/$label-$ds-taxa.tsv.gz" || { echo "no taxa file binner/$taxa"; return 1; }
    extra=(--taxonomy "$W/$label-$ds-taxa.tsv.gz")
  fi
  before=$(wc -l < "$RES/runs.jsonl")
  timeout "$(( $(left) - 5 ))m" pixi run binbench run --dataset "$ds" --config "configs/$config.yaml" \
    --depth "$D/$ds/$depth" --label "$label" --threads "$T" "${extra[@]}" \
    > "$D/logs/run-$label-$ds.log" 2>&1 || { tail -n 20 "$D/logs/run-$label-$ds.log"; return 1; }
  [ "$(wc -l < "$RES/runs.jsonl")" -gt "$before" ] || return 1
  log_run "$ds" "$label" "$dest"
}

metabuli() {  # database, comma-separated datasets[, minimum contig length (default 500)]
  local db=$1 list=$2 floor=${3:-500} ds need="" dir url mb rc t0 maxram
  for ds in ${list//,/ }; do
    exists "$B/binner/datasets/$ds/taxonomy/metabuli-$db-taxa.tsv.gz" \
      && { echo "[$(stamp)] $db on $ds: in the bucket"; continue; }
    need="$need $ds"
  done
  [ -n "$need" ] || return 0
  pixi install --frozen -e metabuli > /dev/null || return 1
  mb="$PWD/.pixi/envs/metabuli/bin"
  "$mb/metabuli" 2>&1 | grep -i version | head -1
  case "$db" in
    gtdb226) url=(https://steineggerlab.s3.amazonaws.com/metabuli/gtdb226.tar.gz
                  https://opendata.mmseqs.org/metabuli/gtdb226.tar.gz) ;;
    hrom) url=(https://opendata.mmseqs.org/metabuli/hrom.tar.gz) ;;
    *) echo "unknown database $db"; return 1 ;;
  esac
  dir="$D/db-$db"; mkdir -p "$dir"
  echo "[$(stamp)] $db: download"
  t0=$(date +%s)
  timeout 75m "$mb/aria2c" -x 16 -s 32 -k 64M --file-allocation=falloc --max-tries=10 --retry-wait=10 \
    --summary-interval=120 --console-log-level=warn --auto-file-renaming=false \
    -d "$D" -o "$db.tar.gz" "${url[@]}" > "$D/logs/download-$db.log" 2>&1
  rc=$?
  echo "$db: aria2c exit $rc after $(( $(date +%s) - t0 )) s, $(du -sh "$D/$db.tar.gz" 2> /dev/null | cut -f1)"
  [ "$rc" = 0 ] || { tail -n 5 "$D/logs/download-$db.log"; return 1; }
  t0=$(date +%s)
  timeout 75m "$mb/rapidgzip" -d -c -P "$T" "$D/$db.tar.gz" 2>> "$D/logs/download-$db.log" \
    | timeout 75m tar -xf - -C "$dir" 2>> "$D/logs/download-$db.log"
  rc=$?
  rm -f "$D/$db.tar.gz"
  echo "$db: unpacking exit $rc after $(( $(date +%s) - t0 )) s"
  [ "$rc" = 0 ] || return 1
  dir="$(dirname "$(find "$dir" -maxdepth 3 -name db.parameters | head -1)")"
  [ -n "$dir" ] && [ -d "$dir" ] || { echo "no db.parameters"; return 1; }
  echo "$db at $dir: $(du -sh "$dir" | cut -f1)"
  cp "$dir/db.parameters" "$D/logs/db-parameters-$db.log"
  maxram=$(( $(free -g | awk 'NR==2 {print $2}') * 87 / 100 ))
  for ds in $need; do
    dataset "$ds" contigs.fna.gz || return 1
    "$PY" - "$D/$ds/contigs.fna.gz" "$W/$ds-500.fna" "$floor" <<'EOF' || return 1
import sys
from binner.io import read_fasta
n = bp = 0
with open(sys.argv[2], "w") as out:
    for name, seq in read_fasta(sys.argv[1]):
        if len(seq) >= int(sys.argv[3]):
            out.write(f">{name}\n{seq}\n")
            n += 1
            bp += len(seq)
print(f"contigs >= {sys.argv[3]} bp: {n}, {bp / 1e9:.3f} Gbp")
EOF
    echo "[$(stamp)] $db on $ds: classify (--max-ram $maxram)"
    t0=$(date +%s)
    rm -rf "$W/mb-$ds"
    timeout "$(( $(left) - 10 ))m" "$mb/metabuli" classify --seq-mode 3 --lineage 1 --match-per-kmer 8 \
      --threads "$T" --max-ram "$maxram" "$W/$ds-500.fna" "$dir" "$W/mb-$ds" "$ds" \
      > "$D/logs/classify-$db-$ds.log" 2>&1
    rc=$?
    echo "$db on $ds: classify exit $rc after $(( $(date +%s) - t0 )) s"
    grep "Reference k-mer search\|Query k-mer number\|Time for processing\|match-per-kmer" \
      "$D/logs/classify-$db-$ds.log" | tail -n 6
    [ "$rc" = 0 ] || return 1
    mkdir -p "$D/$ds/taxonomy"
    gzip -c "$W/mb-$ds/${ds}_classifications.tsv" > "$D/$ds/taxonomy/metabuli-$db-classifications.tsv.gz"
    cp "$W/mb-$ds/${ds}_report.tsv" "$D/$ds/taxonomy/metabuli-$db-report.tsv"
    pixi run binner taxa --metabuli "$D/$ds/taxonomy/metabuli-$db-classifications.tsv.gz" \
      --out "$D/$ds/taxonomy/metabuli-$db-taxa.tsv.gz" > /dev/null || return 1
    sha256sum "$D/$ds/taxonomy/metabuli-$db-"*
    for f in classifications.tsv.gz report.tsv taxa.tsv.gz; do  # the taxa file last: the done mark
      put "$D/$ds/taxonomy/metabuli-$db-$f" "$B/binner/datasets/$ds/taxonomy/" || return 1
    done
    rm -rf "$W/mb-$ds" "$W/$ds-500.fna"
  done
  rm -rf "$D/db-$db"
}

embed() {  # dataset, samples, name
  local ds=$1 samples=$2 name=$3 dest="$OUT/embed/$3.npz" m="$D/model"
  if exists "$dest"; then echo "[$(stamp)] embed $name: in the bucket"; return 0; fi
  pixi install --frozen -e ml > /dev/null || return 1
  dataset "$ds" contigs.fna.gz || return 1
  mkdir -p "$m"
  gcloud storage cp "$B/binner/models/dnabert-s/*" "$m/" > /dev/null 2>&1 || return 1
  sha256sum "$m/pytorch_model.bin"
  mkdir -p "$W/$name.parts"  # finished chunks survive a preemption in the bucket
  gcloud storage cp "$OUT/embed/$name.parts/*" "$W/$name.parts/" > /dev/null 2>&1 || true
  echo "chunks from an earlier attempt: $(ls "$W/$name.parts" | wc -l)"
  ( while sleep 300; do gcloud storage rsync "$W/$name.parts" "$OUT/embed/$name.parts" > /dev/null 2>&1; done ) &
  local sync=$! rc
  timeout "$(( $(left) - 5 ))m" pixi run -e ml python -I experiments/E069-taxonomy-real/dnabert69.py "$m" \
    "$D/$ds/contigs.fna.gz" "$W/$name.npz" --samples "$samples" --window 2000 --max-windows 2 \
    --threads "$T" --chunk 2000 --parts "$W/$name.parts" > "$D/logs/embed-$name.log" 2>&1
  rc=$?
  kill "$sync" 2> /dev/null
  gcloud storage rsync "$W/$name.parts" "$OUT/embed/$name.parts" > /dev/null 2>&1
  [ "$rc" = 0 ] || { tail -n 20 "$D/logs/embed-$name.log"; return 1; }
  tail -n 2 "$D/logs/embed-$name.log"
  put "$W/$name.npz" "$dest" || return 1
}

split_bins() {  # dataset, bins and taxa (paths under binner/), rank, label: split69.py, scored
  local ds=$1 bins=$2 taxa=$3 rank=$4 label=$5 dest="$OUT/runs/$1/$5"
  if exists "$dest/run.jsonl"; then echo "[$(stamp)] $label on $ds: in the bucket"; return 0; fi
  dataset "$ds" contigs.fna.gz truth.tsv || return 1
  get "$B/binner/$bins" "$W/$label-in.tsv" && get "$B/binner/$taxa" "$W/$label-taxa.tsv.gz" || return 1
  "$PY" experiments/E069-taxonomy-real/split69.py "$D/$ds/contigs.fna.gz" "$W/$label-in.tsv" \
    "$W/$label-taxa.tsv.gz" "$rank" split "$W/$label-bins.tsv" || return 1
  for x in "$label-base:$W/$label-in.tsv" "$label:$W/$label-bins.tsv"; do  # the input, then the split
    pixi run binbench eval --dataset "$ds" --bins "${x#*:}" --label "${x%%:*}" > "$D/logs/eval-${x%%:*}.log" 2>&1 \
      || { tail -n 5 "$D/logs/eval-${x%%:*}.log"; return 1; }
    log_run "$ds" "${x%%:*}" "$OUT/runs/$ds/${x%%:*}" || return 1
  done
  put "$W/$label-bins.tsv" "$dest/bins.tsv" && put "$W/$label-bins.tsv.json" "$dest/split.json"
}

status=0
for step in "$@"; do
  IFS=: read -r kind a b c d <<< "$step"
  echo "[$(stamp)] step $step ($(left) min left)"
  t0=$(date +%s)
  case "$kind" in
    run) run_v0 "$a" "$b" "$c" "$d" ;;
    metabuli) metabuli "$a" "$b" "$c" ;;
    split) IFS=: read -r _ a b c d e <<< "$step"; split_bins "$a" "$b" "$c" "$d" "$e" ;;
    embed) embed "$a" "$b" "$c" ;;
    *) echo "unknown step $step"; false ;;
  esac
  rc=$?
  echo "[$(stamp)] step $step exit $rc after $(( $(date +%s) - t0 )) s; $(tail -n 1 "$D/logs/memory.log" 2> /dev/null)"
  [ "$rc" -eq 0 ] || status=1
  for f in "$D"/logs/*.log; do put "$f" "$OUT/jobs/$JOB/" > /dev/null 2>&1; done
done
exit $status
