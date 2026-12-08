#!/usr/bin/env bash
# E060 on the VM (scripts/gcp.sh run --spot, n2-standard-32, a 200 GB pd-balanced job disk):
# the truth-free depth step from stock strobealign SAM (binner depth), then v0 with it.
#
# Usage: bash vm-e060.sh gi [BUDGET_MIN]                      (job 1; default 170)
#        bash vm-e060.sh rest BUDGET_MIN VARIANTS [M] [SITES]   (job 2; VARIANTS e.g.
#                                                               sam,card+sam-em; M default 100;
#                                                               SITES default "cami2-oral,cami2-skin")
#
# Per site and sample: the mirrored reads (binner/reads/<site>/S<n>.fq.gz) stream from the
# bucket through rapidgzip into stock strobealign 0.20.0 (prep environment; -t 15 --use-index
# -r 150 -p -U -N -1 --st 1.0 -M M, against the card's ten-assembly concatenation, indexed
# once) and `binner depth sample --separator C` (classes, depth columns, statistics; no SAM
# or BAM is kept), two samples at a time. Each sample's files and the mapper's log go to
# binner/runs/E060/<site>/samples/; `binner depth merge` makes depth-sam.tsv.gz (the plain
# columns, then the per-assembly EM columns) in binner/runs/E060/<site>/.
# gi: Gastrointestinal, then timing slices for job 2: the first 1M read pairs of Skin's S1
#     and Oral's S6 at -M 100 and -M 200 (mapping time, kept placements per template).
# rest: Skin and Oral, then `binbench run` (configs/default.yaml, --depth) for each variant
#     (variants.py builds them); each run's folder and run-log line go to
#     binner/runs/E060/<site>/E060-<variant>/ (the line last: the done mark).
# Resumable after a Spot preemption: samples, tables and runs already in the bucket are
# skipped. Truth is read only by the harness's scoring.
set -uo pipefail
MODE="${1:?usage: vm-e060.sh gi|rest ...}"
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E060"
declare -A READS=([cami2-gastrointestinal]=gastrointestinal [cami2-skin]=skin [cami2-oral]=oral)
case "$MODE" in
  gi) SITES="cami2-gastrointestinal"; BUDGET_MIN="${2:-170}"; VARIANTS=""; M=100 ;;
  rest) BUDGET_MIN="${2:?budget}"; VARIANTS="${3:?variants}"; M="${4:-100}"
        SITES="${5:-cami2-oral,cami2-skin}"; SITES="${SITES//,/ }" ;;
  *) echo "unknown mode $MODE"; exit 2 ;;
esac
HERE="$PWD/experiments/E060-alignment-score-depth"
export BINNER_RESULTS="$D/results" BINNER_RUNS="$D/runs"
mkdir -p "$D/logs" "$BINNER_RESULTS" "$BINNER_RUNS/cache"
START=$(date +%s)
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
upload_logs() {
  for f in "$D"/logs/*.log; do
    gcloud storage cp "$f" "$OUT/logs/$(basename "$f" .log)-$BINNER_JOB_ID.log" > /dev/null 2>&1
  done
}
fail() { echo "FAIL: $1"; upload_logs; exit "$2"; }
exists() { gcloud storage ls "$1" > /dev/null 2>&1; }

for env in default prep metabuli; do  # metabuli: rapidgzip
  pixi install --frozen -e "$env" > /dev/null || exit 1
done
SB="$PWD/.pixi/envs/prep/bin/strobealign"
RG="$PWD/.pixi/envs/metabuli/bin/rapidgzip"
BD="$PWD/.pixi/envs/default/bin/binner"
"$SB" --version; "$BD" --version
nproc; free -g; df -h "$D"
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!

reference() {  # site workdir: the card's contigs, decompressed and indexed (-r 150)
  local ds=$1 w=$2
  mkdir -p "$w"
  [ -s "$D/$ds/contigs.fna.gz" ] || gcloud storage cp "$B/binner/datasets/$ds/contigs.fna.gz" \
    "$D/$ds/" > /dev/null 2>&1 || return 1
  [ -s "$w/ref.fa.r150.sti" ] && return 0
  gzip -dc "$D/$ds/contigs.fna.gz" > "$w/ref.fa" || return 1
  local t0; t0=$(date +%s)
  "$SB" -t 32 -i -r 150 "$w/ref.fa" > "$D/logs/index-$ds.log" 2>&1 || return 1
  echo "$ds index: $(( $(date +%s) - t0 )) s"
}

map_sample() {  # site sample workdir M
  local ds=$1 s=$2 w=$3 m=$4
  local reads="$B/binner/reads/${READS[$ds]}/$s.fq.gz"
  local t0; t0=$(date +%s)
  gcloud storage cat "$reads" 2> "$w/$s.cat.log" | "$RG" -d -c -P 4 2> "$w/$s.rg.log" \
    | timeout 150m "$SB" -t 15 --use-index -r 150 -p -U -N -1 --st 1.0 -M "$m" "$w/ref.fa" - \
        2> "$w/$s.map.log" \
    | "$BD" depth sample --name "$s" --separator C --out-prefix "$w/$s" --threads 4 \
        > "$w/$s.depth.log" 2>&1
  local rc=("${PIPESTATUS[@]}")
  echo "$ds $s: pipe ${rc[*]} after $(( $(date +%s) - t0 )) s; $(grep -h '^Mapping:' "$w/$s.map.log" | tr -s ' ')"
  [ "${rc[0]}" = 0 ] && [ "${rc[1]}" = 0 ] && [ "${rc[2]}" = 0 ] && [ "${rc[3]}" = 0 ] || return 1
  gcloud storage cp "$w/$s.classes.tsv.gz" "$w/$s.depth.tsv.gz" "$w/$s.map.log" \
    "$w/$s.depth.log" "$OUT/$ds/samples/" > /dev/null 2>&1 || return 1
  gcloud storage cp "$w/$s.json" "$OUT/$ds/samples/" > /dev/null 2>&1 || return 1  # done mark
  rm -f "$w/$s.classes.tsv.gz"
}

for ds in $SITES; do
  w="$D/$ds/e060"
  mkdir -p "$w"
  gcloud storage cp "$B/binner/datasets/$ds/depth.tsv" "$D/$ds/" > /dev/null 2>&1 \
    || fail "fetch $ds/depth.tsv" 3
  if exists "$OUT/$ds/depth-sam.tsv.gz"; then
    echo "$ds: table from the bucket (an earlier attempt)"
    gcloud storage cp "$OUT/$ds/depth-sam.tsv.gz" "$D/$ds/" > /dev/null 2>&1 || fail "fetch $ds table" 4
    continue
  fi
  samples=$(head -1 "$D/$ds/depth.tsv" | cut -f2- | tr '\t' ' ')
  todo=""
  for s in $samples; do
    if exists "$OUT/$ds/samples/$s.json"; then
      gcloud storage cp "$OUT/$ds/samples/$s.depth.tsv.gz" "$w/" > /dev/null 2>&1 || fail "fetch $ds $s" 4
    else
      todo="$todo $s"
    fi
  done
  if [ -n "$todo" ]; then
    echo "[$(stamp)] $ds: reference and index"
    reference "$ds" "$w" || fail "$ds reference" 4
  fi
  echo "[$(stamp)] $ds: mapping${todo:- (none left)} at -M $M"
  set -- $todo
  while [ $# -gt 0 ]; do
    [ "$(left)" -gt 25 ] || fail "no time left to map $ds" 5
    a=$1; shift
    if [ $# -gt 0 ]; then
      b=$1; shift
      map_sample "$ds" "$a" "$w" "$M" & pa=$!
      map_sample "$ds" "$b" "$w" "$M" & pb=$!
      wait $pa || fail "$ds $a mapping" 5
      wait $pb || fail "$ds $b mapping" 5
    else
      map_sample "$ds" "$a" "$w" "$M" || fail "$ds $a mapping" 5
    fi
    upload_logs
  done
  echo "[$(stamp)] $ds: table"
  files=""
  for s in $samples; do files="$files $w/$s.depth.tsv.gz"; done
  "$BD" depth merge --out "$D/$ds/depth-sam.tsv.gz" $files || fail "$ds merge" 6
  gcloud storage cp "$D/$ds/depth-sam.tsv.gz" "$OUT/$ds/" > /dev/null 2>&1 || fail "$ds upload" 6
  rm -f "$w"/ref.fa "$w"/ref.fa.r150.sti
done

if [ "$MODE" = gi ]; then
  echo "[$(stamp)] timing slices"
  for pair in cami2-skin:S1 cami2-oral:S6; do
    ds=${pair%%:*}; s=${pair##*:}
    w="$D/$ds/e060-slice"
    if exists "$OUT/slices/$ds-M200.json"; then echo "skip $ds slices"; continue; fi
    [ "$(left)" -gt 25 ] || { echo "no time left for $ds slices"; continue; }
    reference "$ds" "$w" || fail "$ds slice reference" 7
    ( set +o pipefail
      gcloud storage cat -r 0-319999999 "$B/binner/reads/${READS[$ds]}/$s.fq.gz" 2> /dev/null \
        | gzip -dc 2> /dev/null | head -n 8000000 > "$w/slice.fq" )
    echo "$ds slice: $(( $(wc -l < "$w/slice.fq") / 8 )) pairs"
    for m in 100 200; do
      "$SB" -t 32 --use-index -r 150 -p -U -N -1 --st 1.0 -M "$m" "$w/ref.fa" "$w/slice.fq" \
          2> "$w/$ds-M$m.map.log" \
        | "$BD" depth sample --name slice --separator C --out-prefix "$w/$ds-M$m" --threads 8 \
          > /dev/null 2>&1
      echo "$ds -M $m: $(grep -h '^Mapping:' "$w/$ds-M$m.map.log" | tr -s ' ')"
      gcloud storage cp "$w/$ds-M$m.map.log" "$OUT/slices/" > /dev/null 2>&1
      gcloud storage cp "$w/$ds-M$m.json" "$OUT/slices/" > /dev/null 2>&1
    done
    rm -rf "$w"
  done
fi

if [ "$MODE" = rest ]; then
  echo "[$(stamp)] inputs for v0"
  gcloud storage cp "$B/binner/refs/semibin2-marker.hmm" "$D/" > /dev/null 2>&1 || fail "refs" 8
  pixi run binbench refs --from "$D/semibin2-marker.hmm" || fail "refs install" 8
  gcloud storage cp "$B/binner/runs/E051/marker-cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1 \
    || fail "fetch E051 marker caches" 8
  for ds in $SITES; do  # contigs: only fetched above when the site was mapped in this job
    for f in contigs.fna.gz truth.tsv; do
      [ -s "$D/$ds/$f" ] || gcloud storage cp "$B/binner/datasets/$ds/$f" "$D/$ds/" \
        > /dev/null 2>&1 || fail "fetch $ds $f" 8
    done
  done
  echo "[$(stamp)] v0 runs"
  rcs=0
  for ds in $SITES; do
    for variant in ${VARIANTS//,/ }; do
      label="E060-$variant"
      dest="$OUT/$ds/$label"
      if exists "$dest/run.jsonl"; then echo "skip $ds $label (done before)"; continue; fi
      table="$D/$ds/depth-$variant.tsv.gz"
      pixi run python "$HERE/variants.py" "$variant" "$D/$ds/depth.tsv" "$D/$ds/depth-sam.tsv.gz" \
        "$table" || fail "$ds $variant table" 9
      [ "$(left)" -gt 10 ] || { echo "no time left for $ds $label"; rcs=10; continue; }
      echo "[$(stamp)] start $ds $label (timeout $(left) min)"
      before=$(cat "$BINNER_RESULTS/runs.jsonl" 2> /dev/null | wc -l)
      timeout "$(left)m" pixi run binbench run --dataset "$ds" --config configs/default.yaml \
        --depth "$table" --label "$label" --threads 32 > "$D/logs/run-$ds-$label.log" 2>&1
      rc=$?
      after=$(cat "$BINNER_RESULTS/runs.jsonl" 2> /dev/null | wc -l)
      if [ "$rc" = 0 ] && [ "$after" -gt "$before" ]; then
        tail -1 "$BINNER_RESULTS/runs.jsonl" > "$D/logs/$ds-$label.jsonl"
        run_id=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' \
          "$D/logs/$ds-$label.jsonl")
        gcloud storage cp -r "$BINNER_RUNS/$run_id" "$dest/" > /dev/null 2>&1
        gcloud storage cp "$D/logs/$ds-$label.jsonl" "$dest/run.jsonl" > /dev/null 2>&1
      elif [ "$rc" = 0 ]; then
        rc=99
      fi
      echo "[$(stamp)] end $ds $label exit $rc"
      grep -v "UserWarning\|warnings.warn" "$D/logs/run-$ds-$label.log" | grep '"nc"' | head -2
      [ "$rc" = 0 ] || rcs=$rc
      upload_logs
    done
  done
fi
kill "$SAMPLER"
upload_logs
echo "== exit ${rcs:-0}"
exit "${rcs:-0}"
