#!/usr/bin/env bash
# E047 job C, on the VM (scripts/gcp.sh run, n2-standard-32): the tier 1 binners
# that need SemiBin2's split-contig depth or a full multi-split site.
#
# Three lanes run side by side; each writes its tools' outputs under
# $BINNER_DATA/out/<dataset>/<tool>/ and uploads them with `binbench baseline
# --upload` to binner/baselines/. Scoring happens on the Mac (binbench eval).
#   1. SemiBin2 on the multi-split sites, one at a time, 32 threads (five
#      samples train at once): Oral from split depth (--ignore-bams, the route
#      check), then Gastrointestinal and Skin.
#   2. VAMB (4 threads) and MetaBAT2 on Gastrointestinal and Skin, then the
#      MetaBAT2 diagnostic on Oral: depth from jgi_summarize_bam_contig_depths
#      (mean and variance from the BAMs) instead of --aemb.
#   3. SemiBin2 single_easy_bin on the three MAM targets, one at a time.
set -uo pipefail
D="$BINNER_DATA"
B="$BINNER_BUCKET"
mkdir -p "$D/out" "$D/logs"
MULTI="cami2-oral cami2-gastrointestinal cami2-skin"
MAM="cami2-oral-mam-s6 cami2-gastrointestinal-mam-s0 cami2-skin-mam-s1"
for ds in $MULTI $MAM; do
  gcloud storage cp -r "$B/binner/datasets/$ds" "$D/" > "$D/logs/fetch-$ds.log" 2>&1 \
    || { echo "fetch $ds failed"; exit 1; }
done
for e in default metabat2 vamb semibin2; do pixi install --frozen -e "$e" || exit 1; done

baseline() {  # dataset tool threads [extra args]
  local ds=$1 tool=$2 threads=$3; shift 3
  local name="$tool$( [ "$*" = "--ignore-bams" ] && echo -nobams )"
  echo "[$(date -u +%FT%TZ)] start $ds $name"
  pixi run binbench baseline --tool "$tool" --dataset "$ds" --out "$D/out/$ds/$name" \
    --threads "$threads" --upload "$@" > "$D/logs/$ds-$name.log" 2>&1
  local rc=$?
  echo "$ds $name $rc" >> "$D/rc.txt"
  echo "[$(date -u +%FT%TZ)] end $ds $name exit $rc"
}

metabat2_jgi() {  # MetaBAT2 with its own depth tool on Oral's BAMs (diagnostic)
  local ds=cami2-oral out="$D/out/cami2-oral/metabat2-jgi"
  mkdir -p "$out/bins"
  echo "[$(date -u +%FT%TZ)] start metabat2-jgi"
  {
    OMP_NUM_THREADS=8 pixi run -e metabat2 jgi_summarize_bam_contig_depths \
      --outputDepth "$out/depth.jgi.txt" "$D/$ds"/bam/*.bam \
    && pixi run -e metabat2 metabat2 -i "$D/$ds/contigs.fna.gz" \
      -a "$out/depth.jgi.txt" -o "$out/bins/bin" -t 4 --seed 1 \
    && pixi run python -c "
from pathlib import Path
from binbench.baselines import read_fasta_bins, write_binning
write_binning(read_fasta_bins(Path('$out/bins'), 'bin.*.fa'), Path('$out/bins.tsv'))"
  } > "$out/tool.log" 2>&1
  local rc=$?
  head -3 "$out/depth.jgi.txt" | cut -c1-300 >> "$out/tool.log"
  gcloud storage cp "$out/bins.tsv" "$out/tool.log" \
    "$B/binner/baselines/cami2-oral-metabat2-jgi-$(date -u +%Y%m%dT%H%M%SZ)/"
  echo "cami2-oral metabat2-jgi $rc" >> "$D/rc.txt"
  echo "[$(date -u +%FT%TZ)] end metabat2-jgi exit $rc"
}

lane1() {
  baseline cami2-oral semibin2 32 --ignore-bams
  baseline cami2-gastrointestinal semibin2 32
  baseline cami2-skin semibin2 32
}
lane2() {
  for ds in cami2-gastrointestinal cami2-skin; do
    baseline "$ds" vamb 4
    baseline "$ds" metabat2 4
  done
  metabat2_jgi
}
lane3() {
  for ds in $MAM; do baseline "$ds" semibin2 6; done
}

lane1 & lane2 & lane3 &
wait
echo "== exit codes"
cat "$D/rc.txt"
for log in "$D"/logs/*.log; do echo "== $log"; tail -5 "$log"; done
# The job fails if any tool failed.
! awk '$3 != 0' "$D/rc.txt" | grep -q .
