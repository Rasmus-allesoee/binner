#!/usr/bin/env bash
# E057 step 3 on the VM (scripts/gcp.sh run --spot, n2-standard-32, a 300 GB pd-balanced
# job disk): strain-aware depth by EM over tied placements, then v0 with it.
#
# Usage: bash vm-e057.sh [BUDGET_MIN]   (default 340: the job's cap is 6 h)
#
# 1. Build strobealign 0.20.0 with strobealign-em.patch (build-strobealign-em.sh).
# 2. Per site (Gastrointestinal, Skin, Oral): the card's contigs as the reference, indexed
#    once with the card's command (-i -r 150). Each sample's mirrored reads
#    (binner/reads/<site>/S<n>.fq.gz) stream from the bucket through rapidgzip into
#    `strobealign --use-index -r 150 -p --aemb --aemb-em 1000 --aemb-classes`, two samples
#    at a time with 16 threads each. Per sample: the three-column table (contig, plain
#    --aemb, EM) and the equivalence classes go to binner/runs/E057/<site>/aemb/.
#    `depth_tables.py` then checks that the plain column reproduces the card's depth
#    and writes depth-em.tsv.gz and depth-plain-em.tsv.gz to binner/runs/E057/<site>/.
# 3. `depth_diagnostics.py` on the card's depth, EM, plain + EM and the oracle (made on
#    the Mac from truth; binner/runs/E057/oracle/<site>.tsv.gz): twin ratios and kNN.
# 4. `binbench run` with configs/default.yaml and --depth: EM (label E057-em), plain + EM
#    (E057-em-beside), oracle (E057-oracle, diagnostic). Each run's folder and run-log line
#    go to binner/runs/E057/<site>/<label>/ (the line last: the done mark).
# Resumable after a Spot preemption: samples, depth tables, diagnostics and runs already in
# the bucket are skipped. Truth is read only by the harness's scoring and the diagnostics.
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E057"
SITES="cami2-gastrointestinal cami2-skin cami2-oral"
declare -A READS=([cami2-gastrointestinal]=gastrointestinal [cami2-skin]=skin [cami2-oral]=oral)
EM_ITERATIONS=1000
HERE="$PWD/experiments/E057-strain-aware-depth"
export BINNER_RESULTS="$D/results" BINNER_RUNS="$D/runs"
mkdir -p "$D/logs" "$D/bin" "$BINNER_RESULTS" "$BINNER_RUNS/cache"
START=$(date +%s)
BUDGET_MIN="${1:-340}"
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
upload_logs() {
  for f in "$D"/logs/*.log; do
    gcloud storage cp "$f" "$OUT/logs/$(basename "$f" .log)-$BINNER_JOB_ID.log" > /dev/null 2>&1
  done
}
fail() { echo "FAIL: $1"; upload_logs; exit "$2"; }
exists() { gcloud storage ls "$1" > /dev/null 2>&1; }

pixi install --frozen -e default || exit 1
pixi install --frozen -e metabuli || exit 1   # rapidgzip
RG="$PWD/.pixi/envs/metabuli/bin/rapidgzip"
nproc; free -g; df -h "$D"
echo "[$(stamp)] build strobealign-em"
PIXI=pixi bash "$HERE/build-strobealign-em.sh" "$D/bin" > "$D/logs/build.log" 2>&1 \
  || fail "build strobealign-em" 2
SB="$D/bin/strobealign"
"$SB" --version

( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!

map_sample() {  # site sample workdir
  local ds=$1 s=$2 w=$3
  local reads="$B/binner/reads/${READS[$ds]}/$s.fq.gz"
  local t0; t0=$(date +%s)
  gcloud storage cat "$reads" 2> "$w/$s.cat.log" | "$RG" -d -c -P 4 2> "$w/$s.rg.log" \
    | timeout 60m "$SB" -t 16 --use-index -r 150 -p --aemb --aemb-em "$EM_ITERATIONS" \
        --aemb-classes "$w/$s.classes.tsv.gz" "$w/ref.fa" - > "$w/$s.tsv" 2> "$w/$s.log"
  local rc=("${PIPESTATUS[@]}")
  echo "$ds $s: pipe ${rc[*]} after $(( $(date +%s) - t0 )) s; $(grep -h 'EM over\|equivalence' "$w/$s.log" | tr '\n' ' ')"
  [ "${rc[0]}" = 0 ] && [ "${rc[1]}" = 0 ] && [ "${rc[2]}" = 0 ] || return 1
  gcloud storage cp "$w/$s.tsv" "$w/$s.classes.tsv.gz" "$w/$s.log" "$OUT/$ds/aemb/" > /dev/null 2>&1 || return 1
  rm -f "$w/$s.classes.tsv.gz"
}

echo "[$(stamp)] inputs"
gcloud storage cp "$B/binner/refs/semibin2-marker.hmm" "$D/" > /dev/null 2>&1 || fail "refs" 3
pixi run binbench refs --from "$D/semibin2-marker.hmm" || fail "refs install" 3
gcloud storage cp "$B/binner/runs/E051/marker-cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1 \
  || fail "fetch E051 marker caches" 3
for ds in $SITES; do
  mkdir -p "$D/$ds"
  for f in contigs.fna.gz depth.tsv truth.tsv; do
    gcloud storage cp "$B/binner/datasets/$ds/$f" "$D/$ds/" > /dev/null 2>&1 || fail "fetch $ds/$f" 3
  done
  gcloud storage cp "$OUT/oracle/$ds.tsv.gz" "$D/$ds/depth-oracle.tsv.gz" > /dev/null 2>&1 \
    || fail "fetch the $ds oracle" 3
done

for ds in $SITES; do
  w="$D/$ds/e057"
  mkdir -p "$w"
  if exists "$OUT/$ds/depth-em.tsv.gz" && exists "$OUT/$ds/depth-plain-em.tsv.gz"; then
    echo "$ds: depth tables from the bucket (an earlier attempt)"
    gcloud storage cp "$OUT/$ds/depth-em.tsv.gz" "$OUT/$ds/depth-plain-em.tsv.gz" "$D/$ds/" \
      > /dev/null 2>&1 || fail "fetch $ds depth tables" 4
    continue
  fi
  echo "[$(stamp)] $ds: reference and index"
  gzip -dc "$D/$ds/contigs.fna.gz" > "$w/ref.fa"
  t0=$(date +%s)
  "$SB" -t 32 -i -r 150 "$w/ref.fa" > "$D/logs/index-$ds.log" 2>&1 || fail "$ds index" 4
  echo "$ds index: $(( $(date +%s) - t0 )) s"
  samples=$(head -1 "$D/$ds/depth.tsv" | cut -f2- | tr '\t' ' ')
  todo=""
  for s in $samples; do
    if exists "$OUT/$ds/aemb/$s.tsv"; then
      gcloud storage cp "$OUT/$ds/aemb/$s.tsv" "$w/" > /dev/null 2>&1 || fail "fetch $ds $s" 4
    else
      todo="$todo $s"
    fi
  done
  echo "[$(stamp)] $ds: mapping${todo:- (none left)}"
  set -- $todo
  while [ $# -gt 0 ]; do
    [ "$(left)" -gt 20 ] || fail "no time left to map $ds" 5
    a=$1; shift
    if [ $# -gt 0 ]; then
      b=$1; shift
      map_sample "$ds" "$a" "$w" & pa=$!
      map_sample "$ds" "$b" "$w" & pb=$!
      wait $pa || fail "$ds $a mapping" 5
      wait $pb || fail "$ds $b mapping" 5
    else
      map_sample "$ds" "$a" "$w" || fail "$ds $a mapping" 5
    fi
  done
  cat "$w"/*.log > "$D/logs/map-$ds.log" 2> /dev/null
  echo "[$(stamp)] $ds: depth tables"
  pixi run python "$HERE/depth_tables.py" "$D/$ds/depth.tsv" "$w" "$D/$ds" \
    | tee "$D/logs/depth-tables-$ds.log" || fail "$ds depth tables" 6
  gcloud storage cp "$D/$ds/depth-em.tsv.gz" "$D/$ds/depth-plain-em.tsv.gz" "$OUT/$ds/" \
    > /dev/null 2>&1 || fail "$ds depth upload" 6
  rm -f "$w"/ref.fa*
  upload_logs
done

echo "[$(stamp)] depth diagnostics"
for ds in $SITES; do
  if exists "$OUT/$ds/depth-diagnostics-$ds.json"; then
    echo "skip $ds diagnostics (done before)"
    continue
  fi
  [ "$(left)" -gt 30 ] || { echo "no time left for $ds diagnostics"; continue; }
  timeout 40m pixi run python "$HERE/depth_diagnostics.py" "$ds" "card=$D/$ds/depth.tsv" \
    "em=$D/$ds/depth-em.tsv.gz" "plain+em=$D/$ds/depth-plain-em.tsv.gz" \
    "oracle=$D/$ds/depth-oracle.tsv.gz" --threads 32 > "$D/logs/diagnostics-$ds.log" 2>&1
  tail -n 5 "$D/logs/diagnostics-$ds.log"
  gcloud storage cp "depth-diagnostics-$ds.json" "$OUT/$ds/" > /dev/null 2>&1
done

echo "[$(stamp)] v0 runs"
rcs=0
for label in E057-em E057-em-beside E057-oracle; do
  case $label in
    E057-em) file=depth-em.tsv.gz ;;
    E057-em-beside) file=depth-plain-em.tsv.gz ;;
    E057-oracle) file=depth-oracle.tsv.gz ;;
  esac
  for ds in $SITES; do
    dest="$OUT/$ds/$label"
    if exists "$dest/run.jsonl"; then
      echo "skip $ds $label (done before)"
      continue
    fi
    [ "$(left)" -gt 10 ] || { echo "no time left for $ds $label"; rcs=10; continue; }
    echo "[$(stamp)] start $ds $label (timeout $(left) min)"
    before=$(cat "$BINNER_RESULTS/runs.jsonl" 2> /dev/null | wc -l)
    timeout "$(left)m" pixi run binbench run --dataset "$ds" --config configs/default.yaml \
      --depth "$D/$ds/$file" --label "$label" --threads 32 > "$D/logs/run-$ds-$label.log" 2>&1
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
kill "$SAMPLER"
upload_logs
echo "== exit $rcs"
exit "$rcs"
