#!/usr/bin/env bash
# E074 on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): stage 0, per-contig gene
# content in CheckM2's terms for each dataset, computed once and kept in the bucket.
#
# Usage: bash vm-e074.sh BUDGET_MIN STEP [STEP ...]
#   checkm2db   the CheckM2 database from the bucket (E070's copy, Zenodo 14897628, v3)
#   annot:ID    dataset ID's contigs of at least 1 kb: genes (pyrodigal, metagenomic mode),
#               DIAMOND against CheckM2's database with CheckM2's settings, per-contig KO counts
#               and protein metadata (annot74.py) -> binner/runs/E074/annot/ID.npz, with the
#               DIAMOND table (ID.diamond.tsv.gz) beside it. Skipped if the npz is in the bucket.
# A finished step's result is in the bucket, so a Spot reclaim repeats only the step it stopped.
set -uo pipefail
BUDGET_MIN="${1:?usage: vm-e074.sh BUDGET_MIN STEP [STEP ...]}"; shift
D="${BINNER_DATA:?}"; B="${BINNER_BUCKET:?}"; OUT="$B/binner/runs/E074"
JOB="${BINNER_JOB_ID:-local}"
mkdir -p "$D/logs" "$D/work"
W="$D/work"
START=$(date +%s)
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
exists() { gcloud storage ls "$1" > /dev/null 2>&1; }
get() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }
put() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }

echo "[$(stamp)] E074 job $JOB on $(hostname): $*"
T=$(nproc)
echo "threads $T; $(free -g | awk 'NR==2 {print $2 " GB"}'); budget $BUDGET_MIN min"
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!
trap 'kill $SAMPLER 2> /dev/null' EXIT
pixi install --frozen -e default > /dev/null || { echo "FAIL: pixi install default"; exit 2; }
PY="$PWD/.pixi/envs/default/bin/python"
HERE="$PWD/experiments/E074-gene-content-quality"

checkm2db() {
  local dir="$D/checkm2db" f
  pixi install --frozen -e checkm2 > /dev/null || return 1
  mkdir -p "$dir"
  f=$(gcloud storage ls "$B/binner/refs/checkm2/*.dmnd" 2> /dev/null | head -1)
  [ -n "$f" ] || { echo "no CheckM2 database in the bucket"; return 1; }
  [ -s "$dir/$(basename "$f")" ] || get "$f" "$dir/" || return 1
  CHECKM2DB="$dir/$(basename "$f")"; export CHECKM2DB
  DIAMOND="$PWD/.pixi/envs/checkm2/bin/diamond"; export DIAMOND
  FEATURES=$(ls "$PWD"/.pixi/envs/checkm2/lib/python3*/site-packages/checkm2/data/feature_ordering.json | head -1)
  export FEATURES
  echo "CheckM2 database: $CHECKM2DB, md5 $(md5sum "$CHECKM2DB" | cut -c1-32); $("$DIAMOND" version)"
  echo "feature ordering: $FEATURES"
}

annot() {  # ID
  local ds=$1 t0
  if exists "$OUT/annot/$ds.npz"; then echo "[$(stamp)] annot $ds: in the bucket"; return 0; fi
  [ -n "${CHECKM2DB:-}" ] || checkm2db || return 1
  mkdir -p "$D/$ds"
  [ -s "$D/$ds/contigs.fna.gz" ] || get "$B/binner/datasets/$ds/contigs.fna.gz" "$D/$ds/" || return 1
  t0=$(date +%s)
  "$PY" "$HERE/annot74.py" genes "$D/$ds/contigs.fna.gz" 1000 "$T" "$W/$ds.faa" "$W/$ds.meta.npz" || return 1
  echo "[$(stamp)] annot $ds: genes after $(( $(date +%s) - t0 )) s"
  t0=$(date +%s)
  # CheckM2 1.1.0's DIAMOND call (diamond.py, defaultValues.py), with a larger block for speed
  "$DIAMOND" blastp --outfmt 6 qseqid sseqid pident evalue bitscore --max-target-seqs 1 \
    --query "$W/$ds.faa" -o "$W/$ds.diamond.tsv" --threads "$T" --db "$CHECKM2DB" \
    --query-cover 80 --subject-cover 80 --id 30 --evalue 1e-05 --block-size 6 --index-chunks 1 \
    --tmpdir "$W" --quiet || return 1
  echo "[$(stamp)] annot $ds: DIAMOND after $(( $(date +%s) - t0 )) s, $(wc -l < "$W/$ds.diamond.tsv") hits"
  "$PY" "$HERE/annot74.py" kos "$W/$ds.meta.npz" "$W/$ds.diamond.tsv" "$FEATURES" "$W/$ds.npz" || return 1
  gzip -f "$W/$ds.diamond.tsv"
  put "$W/$ds.diamond.tsv.gz" "$OUT/annot/" && put "$W/$ds.npz" "$OUT/annot/" || return 1
  rm -f "$W/$ds.faa"
}

status=0
for step in "$@"; do
  IFS=: read -r kind a <<< "$step"
  echo "[$(stamp)] step $step ($(left) min left)"
  t0=$(date +%s)
  case "$kind" in
    checkm2db) checkm2db ;;
    annot) annot "$a" ;;
    *) echo "unknown step $step"; false ;;
  esac
  rc=$?
  echo "[$(stamp)] step $step exit $rc after $(( $(date +%s) - t0 )) s; $(tail -n 1 "$D/logs/memory.log" 2> /dev/null)"
  [ "$rc" -eq 0 ] || status=1
  for f in "$D"/logs/*.log; do put "$f" "$OUT/jobs/$JOB/" > /dev/null 2>&1; done
done
exit $status
