#!/usr/bin/env bash
# Milestone 1 step 4 pilot: how fast can step 5 download and map CAMI II reads?
# Runs on the VM inside a `scripts/gcp.sh run` job, in the `prep` pixi environment:
#
#   scripts/gcp.sh run --machine-type n2-standard-32 --disk-gb 100 --max-hours 3 \
#     --label pilot -- pixi run -e prep bash scripts/pilot-mapping.sh
#
# Sample: CAMI II toy human Oral sample 6 (the planned Oral MAM target).
# Measures, writing timings.tsv to the data disk and the job's bucket folder:
#   - download: one 1 GiB segment in one HTTP stream, then the whole read file as
#     its segments in parallel (each segment's MD5, the total size and gzip checked);
#   - strobealign index build for the sample's gold-standard assembly;
#   - mapping of a 4-million-pair subsample: --aemb and SAM -> BAM, at 8 and at
#     all threads; then the whole sample with --aemb at all threads.
set -euo pipefail

THREADS="$(nproc)"
SUB_PAIRS=4000000
BASE="https://openstack.cebitec.uni-bielefeld.de:8080/swift/v1/CAMI_Oral/short_read/2017.12.04_18.45.54_sample_6"
READS_BYTES=5174041407
OUT="${BINNER_DATA:?needs a data disk}/pilot"
mkdir -p "$OUT"
cd "$OUT"
TSV="$OUT/timings.tsv"
printf 'step\tthreads\tseconds\tdetail\n' >"$TSV"

now() { date +%s.%N; }
record() { # step threads start detail
  local secs
  secs="$(awk -v a="$3" -v b="$(now)" 'BEGIN{printf "%.1f", b-a}')"
  printf '%s\t%s\t%s\t%s\n' "$1" "$2" "$secs" "$4" | tee -a "$TSV"
}

echo "machine: $THREADS vCPUs; $(free -g | awk 'NR==2{print $2}') GB RAM"
strobealign --version
samtools --version | head -1

# CAMI's Swift store keeps each read file as 1 GiB segments (header
# x-object-manifest). Byte ranges on the main object return 401, but each
# segment can be fetched (and range-requested) and has its MD5 as ETag.
manifest="$(curl -fsSI "$BASE/reads/anonymous_reads.fq.gz" | tr -d '\r' |
  awk -F': ' 'tolower($1)=="x-object-manifest"{print $2}')"
SEG_BASE="${BASE%%/CAMI_Oral/*}/$manifest"
: >segments.tsv
for i in $(seq 0 99); do
  name="$(printf '%08d' "$i")"
  head="$(curl -sI "$SEG_BASE$name" | tr -d '\r')"
  printf '%s' "$head" | head -1 | grep -q ' 200' || break
  printf '%s\t%s\t%s\n' "$name" \
    "$(printf '%s' "$head" | awk -F': ' 'tolower($1)=="content-length"{print $2}')" \
    "$(printf '%s' "$head" | awk -F': ' 'tolower($1)=="etag"{gsub(/"/,"",$2); print $2}')" >>segments.tsv
done
NSEG="$(wc -l <segments.tsv)"
echo "read file: $NSEG segments"

# Download, one stream: the first segment (1 GiB).
t="$(now)"
curl -fsS -o one-stream.part "$SEG_BASE$(head -1 segments.tsv | cut -f1)"
b="$(stat -c %s one-stream.part)"
record download-1-stream 1 "$t" "$b bytes"
rm -f one-stream.part

# Download, one stream per segment in parallel: the whole file, MD5-checked.
t="$(now)"
while IFS=$'\t' read -r name _ _; do
  curl -fsS --retry 5 -o "seg.$name" "$SEG_BASE$name" &
done <segments.tsv
wait
while IFS=$'\t' read -r name bytes md5; do
  [ "$(stat -c %s "seg.$name")" = "$bytes" ] || { echo "segment $name: wrong size"; exit 1; }
  [ "$(md5sum "seg.$name" | cut -d' ' -f1)" = "$md5" ] || { echo "segment $name: MD5 mismatch"; exit 1; }
done <segments.tsv
cut -f1 segments.tsv | while read -r name; do cat "seg.$name"; done >reads.fq.gz
rm -f seg.*
b="$(stat -c %s reads.fq.gz)"
record "download-$NSEG-streams" "$NSEG" "$t" "$b bytes, segment MD5s checked"
[ "$b" = "$READS_BYTES" ] || { echo "size mismatch: $b"; exit 1; }

t="$(now)"
lines="$(pigz -dc -p "$THREADS" reads.fq.gz | wc -l)"
record gzip-check-and-count "$THREADS" "$t" "$((lines / 8)) read pairs (interleaved)"
TOTAL_PAIRS=$((lines / 8))

curl -fsS -o gsa.fasta.gz "$BASE/contigs/anonymous_gsa.fasta.gz"
pigz -dc gsa.fasta.gz >gsa.fasta
gsa_bp="$(grep -v '^>' gsa.fasta | tr -d '\n' | wc -c)"
echo "gold-standard assembly: $gsa_bp bp, $(grep -c '^>' gsa.fasta) contigs"

# Subsample of SUB_PAIRS pairs (8 lines per interleaved pair).
set +o pipefail  # head closes the pipe early on purpose
pigz -dc -p "$THREADS" reads.fq.gz | head -n $((SUB_PAIRS * 8)) | pigz -1 -p "$THREADS" >sub.fq.gz
set -o pipefail

# Index (reused by all mapping runs below).
t="$(now)"
strobealign -t "$THREADS" -i -r 150 gsa.fasta >/dev/null 2>index.log
record index-build "$THREADS" "$t" "$gsa_bp bp reference"

for th in 8 "$THREADS"; do
  t="$(now)"
  strobealign -t "$th" --use-index -r 150 -p --aemb gsa.fasta sub.fq.gz >"aemb.$th.tsv" 2>"aemb.$th.log"
  record map-aemb-subsample "$th" "$t" "$SUB_PAIRS pairs"
  t="$(now)"
  strobealign -t "$th" --use-index -r 150 -p gsa.fasta sub.fq.gz 2>"sam.$th.log" |
    samtools view -@ 4 -b -o "sub.$th.bam" -
  record map-sam-bam-subsample "$th" "$t" "$SUB_PAIRS pairs, $(stat -c %s "sub.$th.bam") BAM bytes"
done

t="$(now)"
strobealign -t "$THREADS" --use-index -r 150 -p --aemb gsa.fasta reads.fq.gz >aemb.full.tsv 2>aemb.full.log
record map-aemb-full "$THREADS" "$t" "$TOTAL_PAIRS pairs"

echo "total read pairs: $TOTAL_PAIRS; subsample fraction: $(awk -v s=$SUB_PAIRS -v t=$TOTAL_PAIRS 'BEGIN{printf "%.3f", s/t}')"
cat "$TSV"
[ -z "${BINNER_BUCKET:-}" ] || gcloud storage cp "$TSV" "$BINNER_BUCKET/binner/jobs/$BINNER_JOB_ID/timings.tsv"
