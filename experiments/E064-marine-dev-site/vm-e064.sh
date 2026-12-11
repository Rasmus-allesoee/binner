#!/usr/bin/env bash
# E064 on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): CAMI II marine as a dev site.
#
# Usage: bash vm-e064.sh prep
#        bash vm-e064.sh depth BUDGET_MIN [MAP_BUDGET_MIN]
#
# prep (job A; c3d-standard-8, 150 GB pd-balanced): `binbench prepare --site marine --upload
#   --mirror-reads` downloads CAMI's PUBLISSO tarballs four at a time, checks each against
#   CAMI's md5sums.txt while extracting, writes the multi-split dataset (contigs.fna.gz,
#   truth.tsv, prepare.json, setup/, mappings/) to binner/datasets/cami2-marine/ and
#   mirrors every sample's reads to binner/reads/marine/S<n>.fq.gz with a record.
#   Resumable: a dataset or read record already in the bucket is not made again.
# depth (job B1; c3d-highmem-30, 300 GB pd-balanced): D039's depth step for every sample.
#   The concatenation is indexed once (strobealign 0.20.0, -r 150). A timing slice (the
#   first 1 M pairs of S0 at -M 200, 30 threads) projects the mapping time; above
#   MAP_BUDGET_MIN (default 330) the job stops before mapping (exit 7). Then each sample's
#   mirrored reads stream through rapidgzip into `strobealign -t 15 --use-index -r 150 -p -U
#   -N -1 --st 1.0 -M 200` and `binner depth sample --separator C`, two samples at once; each
#   sample's classes, depth, logs and record go to binner/runs/E064/cami2-marine/samples/
#   (the record last: the done mark). `binner depth merge` makes depth-sam.tsv.gz, copied
#   to binner/datasets/cami2-marine/. Then SemiBin2's split-contig depth (`binbench prepare
#   --site marine --split-depth --upload`, reads from the mirror). Resumable after a Spot
#   preemption: samples and tables already in the bucket are skipped.
set -uo pipefail
MODE="${1:?usage: vm-e064.sh prep | depth BUDGET_MIN [MAP_BUDGET_MIN]}"
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E064"
mkdir -p "$D/logs"
stamp() { date -u +%FT%TZ; }
upload_logs() {
  for f in "$D"/logs/*.log; do
    [ -e "$f" ] || continue
    gcloud storage cp "$f" "$OUT/logs/$(basename "$f" .log)-$BINNER_JOB_ID.log" > /dev/null 2>&1
  done
}
fail() { echo "FAIL: $1"; upload_logs; exit "$2"; }
exists() { gcloud storage ls "$1" > /dev/null 2>&1; }
START=$(date +%s)

nproc; free -g; df -h "$D"
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!

case "$MODE" in
  prep)
    pixi install --frozen -e prep > /dev/null || fail "pixi install prep" 2
    echo "[$(stamp)] prepare marine"
    pixi run -e prep binbench prepare --site marine --upload --mirror-reads \
      --parallel-samples 4 --threads "$(nproc)" 2>&1 | tee "$D/logs/prepare.log"
    rc=${PIPESTATUS[0]}
    [ "$rc" = 0 ] || fail "prepare (exit $rc)" 3
    [ -s "$D/cami2-marine/prepare.json" ] && python3 -c '
import json, sys
r = json.load(open(sys.argv[1]))
print({k: r[k] for k in ("contigs", "bp", "genomes", "depth_samples")})
for row in r["timings"]:
    print(row)
' "$D/cami2-marine/prepare.json"
    gcloud storage ls -l "$B/binner/reads/marine/" | tail -n 25
    ;;
  depth)
    BUDGET_MIN="${2:?budget minutes}"; MAP_BUDGET_MIN="${3:-330}"
    left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
    DS=cami2-marine; DSB="$B/binner/datasets/$DS"; W="$D/$DS/e064"; M=200; PAIRS_M=16.7
    mkdir -p "$W"
    for env in default prep metabuli; do  # metabuli: rapidgzip
      pixi install --frozen -e "$env" > /dev/null || fail "pixi install $env" 2
    done
    SB="$PWD/.pixi/envs/prep/bin/strobealign"
    RG="$PWD/.pixi/envs/metabuli/bin/rapidgzip"
    BD="$PWD/.pixi/envs/default/bin/binner"
    "$SB" --version; "$BD" --version
    samples="S0 S1 S2 S3 S4 S5 S6 S7 S8 S9"
    if exists "$DSB/depth-sam.tsv.gz"; then
      echo "[$(stamp)] depth-sam.tsv.gz already in the bucket"
    else
      todo=""
      for s in $samples; do
        if exists "$OUT/$DS/samples/$s.json"; then
          gcloud storage cp "$OUT/$DS/samples/$s.depth.tsv.gz" "$W/" > /dev/null 2>&1 || fail "fetch $s" 4
        else
          todo="$todo $s"
        fi
      done
      if [ -n "$todo" ]; then
        echo "[$(stamp)] reference and index"
        gcloud storage cp "$DSB/contigs.fna.gz" "$D/$DS/" > /dev/null 2>&1 || fail "fetch contigs" 3
        gzip -dc "$D/$DS/contigs.fna.gz" > "$W/ref.fa" || fail "decompress" 3
        t0=$(date +%s)
        "$SB" -t 30 -i -r 150 "$W/ref.fa" > "$D/logs/index.log" 2>&1 || fail "index" 3
        echo "index: $(( $(date +%s) - t0 )) s; $(tail -n 2 "$D/logs/memory.log" | head -n 1)"
        ls -l "$W"
      fi
      if [ -n "$todo" ] && ! exists "$OUT/$DS/slice/S0-M$M.json"; then
        echo "[$(stamp)] timing slice: the first 1 M pairs of S0"
        ( set +o pipefail
          gcloud storage cat -r 0-399999999 "$B/binner/reads/marine/S0.fq.gz" 2> /dev/null \
            | gzip -dc 2> /dev/null | head -n 8000000 > "$W/slice.fq" )
        t0=$(date +%s)
        "$SB" -t 30 --use-index -r 150 -p -U -N -1 --st 1.0 -M "$M" "$W/ref.fa" \
            "$W/slice.fq" 2> "$W/S0-M$M.map.log" \
          | "$BD" depth sample --name slice --separator C --out-prefix "$W/S0-M$M" --threads 8 \
            > /dev/null 2>&1
        sec=$(( $(date +%s) - t0 ))
        echo "slice: $(( $(wc -l < "$W/slice.fq") / 8 )) pairs in $sec s; $(tail -n 2 "$D/logs/memory.log" | head -n 1)"
        grep -h '^Mapping:' "$W/S0-M$M.map.log" | tr -s ' '
        gcloud storage cp "$W/S0-M$M.map.log" "$W/S0-M$M.json" "$OUT/$DS/slice/" > /dev/null 2>&1
        projected=$(python3 -c "print(round($sec * $PAIRS_M * 10 / 60))")
        echo "projected mapping: $projected min for ten samples (budget $MAP_BUDGET_MIN)"
        rm -f "$W/slice.fq" "$W"/S0-M$M.*
        [ "$projected" -le "$MAP_BUDGET_MIN" ] || fail "projected mapping $projected min > $MAP_BUDGET_MIN" 7
      fi
      map_sample() {  # sample
        local s=$1 t0; t0=$(date +%s)
        gcloud storage cat "$B/binner/reads/marine/$s.fq.gz" 2> "$W/$s.cat.log" \
          | "$RG" -d -c -P 4 2> "$W/$s.rg.log" \
          | timeout 240m "$SB" -t 15 --use-index -r 150 -p -U -N -1 --st 1.0 -M "$M" "$W/ref.fa" - \
              2> "$W/$s.map.log" \
          | "$BD" depth sample --name "$s" --separator C --out-prefix "$W/$s" --threads 4 \
              > "$W/$s.depth.log" 2>&1
        local rc=("${PIPESTATUS[@]}")
        echo "[$(stamp)] $s: pipe ${rc[*]} after $(( $(date +%s) - t0 )) s; $(grep -h '^Mapping:' "$W/$s.map.log" | tr -s ' ')"
        [ "${rc[0]}" = 0 ] && [ "${rc[1]}" = 0 ] && [ "${rc[2]}" = 0 ] && [ "${rc[3]}" = 0 ] || return 1
        gcloud storage cp "$W/$s.classes.tsv.gz" "$W/$s.depth.tsv.gz" "$W/$s.map.log" \
          "$W/$s.depth.log" "$OUT/$DS/samples/" > /dev/null 2>&1 || return 1
        gcloud storage cp "$W/$s.json" "$OUT/$DS/samples/" > /dev/null 2>&1 || return 1  # done mark
        rm -f "$W/$s.classes.tsv.gz"
      }
      echo "[$(stamp)] mapping${todo:- (none left)} at -M $M"
      set -- $todo
      while [ $# -gt 0 ]; do
        [ "$(left)" -gt 60 ] || fail "no time left to map" 5
        a=$1; shift
        if [ $# -gt 0 ]; then
          b=$1; shift
          map_sample "$a" & pa=$!
          map_sample "$b" & pb=$!
          wait $pa || fail "$a mapping" 5
          wait $pb || fail "$b mapping" 5
        else
          map_sample "$a" || fail "$a mapping" 5
        fi
        upload_logs
      done
      echo "[$(stamp)] table"
      files=""
      for s in $samples; do files="$files $W/$s.depth.tsv.gz"; done
      "$BD" depth merge --out "$D/$DS/depth-sam.tsv.gz" $files || fail "merge" 6
      gcloud storage cp "$D/$DS/depth-sam.tsv.gz" "$OUT/$DS/" > /dev/null 2>&1 || fail "upload" 6
      gcloud storage cp "$D/$DS/depth-sam.tsv.gz" "$DSB/" > /dev/null 2>&1 || fail "upload" 6
      sha256sum "$D/$DS/depth-sam.tsv.gz"
      rm -f "$W/ref.fa" "$W/ref.fa.r150.sti"
    fi
    if exists "$DSB/split_depth.json"; then
      echo "[$(stamp)] split depth already in the bucket"
    else
      [ "$(left)" -gt 45 ] || fail "no time left for the split depth" 8
      echo "[$(stamp)] split-contig depth for SemiBin2"
      timeout "$(( $(left) - 10 ))m" pixi run -e prep binbench prepare --site marine --split-depth \
        --upload --threads 30 --parallel-samples 2 > "$D/logs/split-depth.log" 2>&1
      rc=$?
      tail -n 30 "$D/logs/split-depth.log"
      [ "$rc" = 0 ] || fail "split depth (exit $rc)" 8
    fi
    ;;
  *) fail "unknown mode $MODE" 2 ;;
esac
kill "$SAMPLER"
upload_logs
echo "== exit 0"
