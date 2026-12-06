#!/usr/bin/env bash
# E058 step 3 on the VM (scripts/gcp.sh run --spot, n2-standard-32, a 100 GB pd-balanced job
# disk): v0 with per-assembly EM depth. The depth tables were made and checked on the Mac
# (asm-em, tables.py) and uploaded to binner/runs/E058/<site>/; the VM builds nothing.
#
# Usage: bash vm-e058.sh [BUDGET_MIN]   (default 170: the job's cap is 3 h)
#
# Per site (Oral first: it decides), `binbench run` with configs/default.yaml and --depth:
# depth-asm-em.tsv.gz (label E058-asm-em: replace) and depth-card-asm-em.tsv.gz
# (E058-asm-em-beside: the card's columns, then asm-em's). Each run's folder and run-log
# line go to binner/runs/E058/<site>/<label>/ (the line last: the done mark). Resumable
# after a Spot preemption: runs already in the bucket are skipped. Truth is read only by
# the harness's scoring.
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E058"
SITES="cami2-oral cami2-skin cami2-gastrointestinal"
export BINNER_RESULTS="$D/results" BINNER_RUNS="$D/runs"
mkdir -p "$D/logs" "$BINNER_RESULTS" "$BINNER_RUNS/cache"
START=$(date +%s)
BUDGET_MIN="${1:-170}"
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
nproc; free -g; df -h "$D"
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!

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
  for f in depth-asm-em.tsv.gz depth-card-asm-em.tsv.gz; do
    gcloud storage cp "$OUT/$ds/$f" "$D/$ds/" > /dev/null 2>&1 || fail "fetch $ds/$f" 3
  done
done

echo "[$(stamp)] v0 runs"
rcs=0
for ds in $SITES; do
  for label in E058-asm-em E058-asm-em-beside; do
    case $label in
      E058-asm-em) file=depth-asm-em.tsv.gz ;;
      E058-asm-em-beside) file=depth-card-asm-em.tsv.gz ;;
    esac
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
