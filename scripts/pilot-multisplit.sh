#!/usr/bin/env bash
# Milestone 1 step 4 pilot, part 2: mapping cost against a multi-split reference.
# Runs on the VM inside a `scripts/gcp.sh run` job, in the `prep` pixi environment:
#
#   scripts/gcp.sh run --machine-type n2-standard-32 --disk-gb 100 --max-hours 2 \
#     --label pilot-ms -- pixi run -e prep bash scripts/pilot-multisplit.sh
#
# Builds the concatenation of all ten Oral per-sample gold-standard assemblies
# (sample-prefixed ids, as step 5 will), then maps Oral sample 6 to it with
# strobealign --aemb and with SAM -> BAM output, at all threads. Part 1
# (pilot-mapping.sh) mapped the same reads to sample 6's own assembly.
set -euo pipefail

THREADS="$(nproc)"
SITE="https://openstack.cebitec.uni-bielefeld.de:8080/swift/v1/CAMI_Oral/short_read/2017.12.04_18.45.54_sample_"
SAMPLES="6 7 8 13 14 15 16 17 18 19"
OUT="${BINNER_DATA:?needs a data disk}/pilot-ms"
mkdir -p "$OUT"
cd "$OUT"
TSV="$OUT/timings.tsv"
printf 'step\tthreads\tseconds\tdetail\n' >"$TSV"
now() { date +%s.%N; }
record() {
  printf '%s\t%s\t%s\t%s\n' "$1" "$2" "$(awk -v a="$3" -v b="$(now)" 'BEGIN{printf "%.1f", b-a}')" "$4" | tee -a "$TSV"
}

# Reads of sample 6, as MD5-checked 1 GiB segments (see pilot-mapping.sh).
t="$(now)"
manifest="$(curl -fsSI "${SITE}6/reads/anonymous_reads.fq.gz" | tr -d '\r' |
  awk -F': ' 'tolower($1)=="x-object-manifest"{print $2}')"
SEG_BASE="${SITE%%/CAMI_Oral/*}/$manifest"
: >segments.tsv
for i in $(seq 0 99); do
  name="$(printf '%08d' "$i")"
  head="$(curl -sI "$SEG_BASE$name" | tr -d '\r')"
  printf '%s' "$head" | head -1 | grep -q ' 200' || break
  printf '%s\t%s\n' "$name" \
    "$(printf '%s' "$head" | awk -F': ' 'tolower($1)=="etag"{gsub(/"/,"",$2); print $2}')" >>segments.tsv
done
while IFS=$'\t' read -r name _; do curl -fsS --retry 5 -o "seg.$name" "$SEG_BASE$name" & done <segments.tsv
wait
while IFS=$'\t' read -r name md5; do
  [ "$(md5sum "seg.$name" | cut -d' ' -f1)" = "$md5" ] || { echo "segment $name: MD5 mismatch"; exit 1; }
done <segments.tsv
cut -f1 segments.tsv | while read -r name; do cat "seg.$name"; done >reads.fq.gz
rm -f seg.*
record download-reads "$(wc -l <segments.tsv)" "$t" "$(stat -c %s reads.fq.gz) bytes"

# All ten per-sample assemblies, concatenated with sample-prefixed contig ids.
t="$(now)"
for s in $SAMPLES; do curl -fsS --retry 5 -o "gsa.$s.fasta.gz" "${SITE}$s/contigs/anonymous_gsa.fasta.gz" & done
wait
record download-assemblies 10 "$t" "$(du -cb gsa.*.fasta.gz | tail -1 | cut -f1) bytes"
for s in $SAMPLES; do pigz -dc "gsa.$s.fasta.gz" | sed "s/^>/>S${s}C/"; done >concat.fasta
bp="$(grep -v '^>' concat.fasta | tr -d '\n' | wc -c)"
echo "concatenation: $bp bp, $(grep -c '^>' concat.fasta) contigs"

t="$(now)"
strobealign -t "$THREADS" -i -r 150 concat.fasta >/dev/null 2>index.log
record index-build "$THREADS" "$t" "$bp bp reference"

t="$(now)"
strobealign -t "$THREADS" --use-index -r 150 -p --aemb concat.fasta reads.fq.gz >aemb.tsv 2>aemb.log
record map-aemb-full "$THREADS" "$t" "sample 6 to the 10-sample concatenation"

t="$(now)"
strobealign -t "$THREADS" --use-index -r 150 -p concat.fasta reads.fq.gz 2>sam.log |
  samtools view -@ 8 -b -o full.bam -
record map-sam-bam-full "$THREADS" "$t" "$(stat -c %s full.bam) BAM bytes"

cat "$TSV"
[ -z "${BINNER_BUCKET:-}" ] || gcloud storage cp "$TSV" "$BINNER_BUCKET/binner/jobs/$BINNER_JOB_ID/timings.tsv"
