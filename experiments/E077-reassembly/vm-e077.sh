#!/usr/bin/env bash
# E077 on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): reassembly of a run's probe
# bins (reasm77.py) from their own sample's reads, with and without bait, scored by CheckM2, our
# markers and (Oral real) truth.
#
# Usage: bash vm-e077.sh BUDGET_MIN STEP [STEP ...]
# Steps run in order; a step whose result is in the bucket is fetched, not repeated, and a
# failing step does not stop the others:
#   prep:SITE        bins of the site's run, our marker quality of every bin, references (skani)
#                    -> binner/runs/E077/SITE/prep.tgz
#   sample:SITE:S    sample S's reads mapped (strobealign) to its references (bait) and to its own
#                    contigs (own pairs), read sets, SPAdes and MEGAHIT -> binner/runs/E077/SITE/S.tgz
#   checkm2:SITE     CheckM2 on every version of the site's samples -> SITE/checkm2.tsv
#   score:SITE       our markers and (Oral) truth per version -> SITE/scores.json
#   cm2dir:NAME      CheckM2 on the FASTA files in binner/runs/E077/fa/NAME/ -> binner/runs/E077/fa/NAME.tsv
#   newds:DS:S1,..   a new cohort card from E070's per-sample MEGAHIT assemblies (vm-e070.sh fetch
#                    and asm): their concatenation, and each sample's reads mapped once (D039:
#                    strobealign -M 200) through `binner depth sample --halves`
#                    -> binner/datasets/DS/{contigs.fna.gz,concat.json,depth-sam.tsv.gz,halves.tsv.gz}
# SITE is cohort (prjna820119-megahit, the default's seed-8 run of E076) or oral
# (cami2-oral-megahit, the same).
set -uo pipefail
BUDGET_MIN="${1:?usage: vm-e077.sh BUDGET_MIN STEP [STEP ...]}"; shift
D="${BINNER_DATA:?}"; B="${BINNER_BUCKET:?}"; OUT="$B/binner/runs/E077"
JOB="${BINNER_JOB_ID:-local}"
E="$PWD/experiments/E077-reassembly"
mkdir -p "$D/logs" "$D/work"
W="$D/work"
START=$(date +%s)
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
exists() { gcloud storage ls "$1" > /dev/null 2>&1; }
get() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }
put() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }

echo "[$(stamp)] E077 job $JOB on $(hostname): $*"
T=$(nproc)
echo "threads $T; $(free -g | awk 'NR==2 {print $2 " GB"}'); budget $BUDGET_MIN min"
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!
trap 'kill $SAMPLER 2> /dev/null' EXIT
for env in default reasm; do
  pixi install --frozen -e "$env" > /dev/null || { echo "FAIL: pixi install $env"; exit 2; }
done
PY="$PWD/.pixi/envs/default/bin/python"; RB="$PWD/.pixi/envs/reasm/bin"
"$RB/spades.py" --version; "$RB/megahit" --version; "$RB/strobealign" --version; "$RB/skani" --version
HMM="$D/refs/semibin2-marker.hmm"
mkdir -p "$D/refs"
[ -s "$HMM" ] || get "$B/binner/refs/semibin2-marker.hmm" "$HMM" || { echo "FAIL: no marker panel"; exit 2; }

site() {  # SITE -> DS, RUN, READS, SD (site folder), SAMPLES
  case $1 in
    cohort) DS=prjna820119-megahit; RUN=E076/runs/E076-cohort-ref-s8/20261224T204607Z-f07d36
            READS=prjna820119; SAMPLES="D10 D20 D24" ;;
    oral)   DS=cami2-oral-megahit; RUN=E076/runs/E076-oral-ref-s8/20261225T015454Z-2bf3f5
            READS=oral; SAMPLES="S6 S16" ;;
    *) echo "unknown site $1"; return 1 ;;
  esac
  SD="$D/e077/$1"; mkdir -p "$SD" "$D/$DS"
}

dataset() {  # files of the dataset, from the bucket into $D/$DS/
  local f
  for f in "$@"; do [ -s "$D/$DS/$f" ] || get "$B/binner/datasets/$DS/$f" "$D/$DS/$f" || return 1; done
}

prep() {  # SITE
  site "$1" || return 1
  if exists "$OUT/$1/prep.tgz"; then
    [ -s "$SD/refs.tsv" ] || { get "$OUT/$1/prep.tgz" "$W/" && tar -xzf "$W/prep.tgz" -C "$SD"; } || return 1
    echo "[$(stamp)] prep $1: from the bucket ($(tail -n +2 "$SD/refs.tsv" | wc -l) references)"; return 0
  fi
  dataset contigs.fna.gz || return 1
  get "$B/binner/runs/$RUN/binner/bins.tsv" "$SD/bins.tsv" || return 1
  cp "$E/targets-$1.tsv" "$SD/targets.tsv" || return 1
  "$PY" "$E/reasm77.py" refs "$SD/bins.tsv" "$D/$DS/contigs.fna.gz" "$SD/targets.tsv" "$HMM" "$SD" \
    "$RB/skani" "$T" 2> "$D/logs/prep-$1.log" || { tail -n 20 "$D/logs/prep-$1.log"; return 1; }
  ( cd "$SD" && tar -czf "$W/prep.tgz" bins.tsv targets.tsv refs.tsv quality.tsv skani.tsv fa $(ls refs-*.fna 2> /dev/null) ) || return 1
  put "$W/prep.tgz" "$OUT/$1/prep.tgz" && put "$SD/refs.tsv" "$OUT/$1/" && put "$SD/quality.tsv" "$OUT/$1/"
}

sample() {  # SITE S
  local s=$2 r1 r2 popt=() files=() t0 src
  site "$1" || return 1
  [ -s "$SD/refs.tsv" ] || { echo "sample $1 $s: run prep first"; return 1; }
  if exists "$OUT/$1/$s.tgz"; then
    [ -d "$SD/$s/versions" ] || { get "$OUT/$1/$s.tgz" "$W/" && mkdir -p "$SD/$s" && tar -xzf "$W/$s.tgz" -C "$SD/$s"; } \
      || return 1
    echo "[$(stamp)] sample $1 $s: from the bucket"; return 0
  fi
  rm -rf "$SD/$s"; mkdir -p "$SD/$s"
  dataset contigs.fna.gz || return 1
  gzip -dc "$D/$DS/contigs.fna.gz" | awk -v p=">${s}C" '/^>/ {keep = (index($0, p) == 1)} keep' > "$W/$s.contigs.fa" \
    || return 1
  echo "[$(stamp)] sample $1 $s: $(grep -c '^>' "$W/$s.contigs.fa") contigs"
  if [ "$READS" = oral ]; then
    r1="$W/$s.fq.gz"; [ -s "$r1" ] || get "$B/binner/reads/oral/$s.fq.gz" "$r1" || get "$B/binner/reads/oral/$s.fq.gz" "$r1" \
      || return 1
    popt=(-p); files=("$r1")
  else
    r1="$W/${s}_1.fq.gz"; r2="$W/${s}_2.fq.gz"
    for f in "$r1" "$r2"; do [ -s "$f" ] || get "$B/binner/reads/$READS/$(basename "$f")" "$f" || return 1; done
    files=("$r1" "$r2")
  fi
  if [ -s "$SD/refs-$s.fna" ]; then  # bait: the sample's reads against its references
    t0=$(date +%s)
    "$RB/strobealign" -t "$T" -U "${popt[@]}" "$SD/refs-$s.fna" "${files[@]}" 2> "$D/logs/bait-$1-$s.log" \
      | "$PY" "$E/reasm77.py" bait "$s" "$SD/$s" > "$SD/$s/bait.json" 2>> "$D/logs/bait-$1-$s.log"
    src=("${PIPESTATUS[@]}")
    echo "[$(stamp)] bait $s: pipe ${src[*]} after $(( $(date +%s) - t0 )) s: $(cat "$SD/$s/bait.json")"
    [ "$(echo "${src[*]}" | tr -d ' 0')" = "" ] || { tail -n 5 "$D/logs/bait-$1-$s.log"; return 1; }
  fi
  t0=$(date +%s)
  "$RB/strobealign" -t "$T" -U "${popt[@]}" "$W/$s.contigs.fa" "${files[@]}" 2> "$D/logs/own-$1-$s.log" \
    | "$PY" "$E/reasm77.py" split "$s" "$SD/$s" > "$SD/$s/split.json" 2>> "$D/logs/own-$1-$s.log"
  src=("${PIPESTATUS[@]}")
  echo "[$(stamp)] own $s: pipe ${src[*]} after $(( $(date +%s) - t0 )) s: $(cat "$SD/$s/split.json")"
  [ "$(echo "${src[*]}" | tr -d ' 0')" = "" ] || { tail -n 5 "$D/logs/own-$1-$s.log"; return 1; }
  rm -f "$W/$s.contigs.fa" "$W/$s.fq.gz" "$W/${s}_1.fq.gz" "$W/${s}_2.fq.gz"
  t0=$(date +%s)
  timeout "$(( $(left) - 10 ))m" "$PY" "$E/reasm77.py" asm "$s" "$SD/$s" "$RB" 4 $(( T / 4 )) \
    > "$D/logs/asm-$1-$s.log" 2>&1 || { tail -n 20 "$D/logs/asm-$1-$s.log"; return 1; }
  echo "[$(stamp)] asm $s: $(( $(date +%s) - t0 )) s, $(ls "$SD/$s/versions" | wc -l) versions"
  rm -rf "$SD/$s/own" "$SD/$s/bait" "$SD/$s/place.tsv" "$SD/$s/bait-names.txt" "$SD/$s/asm"
  ( cd "$SD/$s" && tar -czf "$W/$s.tgz" versions asm-stats.json nm.json split.json $(ls bait.json 2> /dev/null) ) \
    && put "$W/$s.tgz" "$OUT/$1/$s.tgz" && cp "$D/logs/asm-$1-$s.log" "$W/asm-$s.log" && put "$W/asm-$s.log" "$OUT/$1/"
}

fetch_sample() {  # SITE S: a finished sample's versions, local or from the bucket (never recomputed)
  [ -d "$SD/$2/versions" ] && return 0
  get "$OUT/$1/$2.tgz" "$W/" && mkdir -p "$SD/$2" && tar -xzf "$W/$2.tgz" -C "$SD/$2"
}

checkm2db() {  # E070's copy of CheckM2's database, then CheckM2's own test
  local dir="$D/checkm2db" f
  [ -n "${CHECKM2DB:-}" ] && [ -s "$CHECKM2DB" ] && return 0
  pixi install --frozen -e checkm2 > /dev/null || return 1
  mkdir -p "$dir"
  f=$(gcloud storage ls "$B/binner/refs/checkm2/*.dmnd" 2> /dev/null | head -1)
  [ -n "$f" ] || { echo "no CheckM2 database in the bucket"; return 1; }
  [ -s "$dir/$(basename "$f")" ] || get "$f" "$dir/" || return 1
  CHECKM2DB="$dir/$(basename "$f")"; export CHECKM2DB
  pixi run --frozen -e checkm2 checkm2 testrun --threads "$T" --database_path "$CHECKM2DB" \
    > "$D/logs/checkm2-testrun.log" 2>&1 || { tail -n 20 "$D/logs/checkm2-testrun.log"; return 1; }
  echo "[$(stamp)] CheckM2 database ready: $(tail -n 1 "$D/logs/checkm2-testrun.log")"
}

checkm2() {  # SITE
  local s n
  site "$1" || return 1
  if exists "$OUT/$1/checkm2.tsv"; then get "$OUT/$1/checkm2.tsv" "$SD/"; echo "[$(stamp)] checkm2 $1: from the bucket"; return 0; fi
  checkm2db || return 1
  rm -rf "$W/cm2-$1"; mkdir -p "$W/cm2-$1/in"
  for s in $SAMPLES; do
    fetch_sample "$1" "$s" || { echo "checkm2 $1: no versions for $s"; return 1; }
    for f in "$SD/$s/versions/"*.fna; do ln -s "$f" "$W/cm2-$1/in/"; done
  done
  n=$(ls "$W/cm2-$1/in" | wc -l)
  pixi run --frozen -e checkm2 -- checkm2 predict --input "$W/cm2-$1/in" -x .fna --output-directory "$W/cm2-$1/out" \
    --threads "$T" --database_path "$CHECKM2DB" --remove_intermediates --force > "$D/logs/checkm2-$1.log" 2>&1 \
    || { tail -n 20 "$D/logs/checkm2-$1.log"; return 1; }
  cp "$W/cm2-$1/out/quality_report.tsv" "$SD/checkm2.tsv"
  echo "[$(stamp)] checkm2 $1: $n inputs, $(( $(wc -l < "$SD/checkm2.tsv") - 1 )) rows"
  [ "$(( $(wc -l < "$SD/checkm2.tsv") - 1 ))" = "$n" ] || { echo "checkm2 $1: rows differ from inputs"; return 1; }
  put "$SD/checkm2.tsv" "$OUT/$1/"
}

score() {  # SITE
  local s dirs="" extra=()
  site "$1" || return 1
  if exists "$OUT/$1/scores.json"; then echo "[$(stamp)] score $1: in the bucket"; return 0; fi
  [ -s "$SD/checkm2.tsv" ] || checkm2 "$1" || return 1
  for s in $SAMPLES; do fetch_sample "$1" "$s" || return 1; dirs="$dirs,$SD/$s"; done
  if [ "$1" = oral ]; then
    mkdir -p "$D/cami2-oral"
    for f in contigs.fna.gz truth.tsv; do
      [ -s "$D/cami2-oral/$f" ] || get "$B/binner/datasets/cami2-oral/$f" "$D/cami2-oral/$f" || return 1
    done
    for s in $SAMPLES; do
      [ -s "$W/gsa-$s.fna" ] || gzip -dc "$D/cami2-oral/contigs.fna.gz" \
        | awk -v p=">${s}C" '/^>/ {keep = (index($0, p) == 1)} keep' > "$W/gsa-$s.fna" || return 1
    done
    extra=("$W/gsa-SAMPLE.fna" "$D/cami2-oral/truth.tsv" "$RB" "$T")
  fi
  "$PY" "$E/reasm77.py" score "$1" "${dirs#,}" "$HMM" "$SD/checkm2.tsv" "$SD/scores.json" "${extra[@]}" \
    > "$D/logs/score-$1.log" 2>&1 || { tail -n 20 "$D/logs/score-$1.log"; return 1; }
  tail -n 1 "$D/logs/score-$1.log"
  put "$SD/scores.json" "$OUT/$1/"
}

cm2dir() {  # NAME: CheckM2 on a bucket folder of bins
  local name=$1
  if exists "$OUT/fa/$name.tsv"; then echo "[$(stamp)] cm2dir $name: in the bucket"; return 0; fi
  checkm2db || return 1
  rm -rf "$W/cm2dir-$name"; mkdir -p "$W/cm2dir-$name/in"
  gcloud storage cp "$OUT/fa/$name/*.fna" "$W/cm2dir-$name/in/" > /dev/null 2>&1 || return 1
  pixi run --frozen -e checkm2 -- checkm2 predict --input "$W/cm2dir-$name/in" -x .fna \
    --output-directory "$W/cm2dir-$name/out" --threads "$T" --database_path "$CHECKM2DB" \
    --remove_intermediates --force > "$D/logs/cm2dir-$name.log" 2>&1 || { tail -n 20 "$D/logs/cm2dir-$name.log"; return 1; }
  echo "[$(stamp)] cm2dir $name: $(ls "$W/cm2dir-$name/in" | wc -l) inputs, $(( $(wc -l < "$W/cm2dir-$name/out/quality_report.tsv") - 1 )) rows"
  put "$W/cm2dir-$name/out/quality_report.tsv" "$OUT/fa/$name.tsv"
}

newds() {  # DS S1,S2,..
  local ds=$1 list=$2 dsb="$B/binner/datasets/$1" s r t0 src depth_files="" half_files="" bd
  if exists "$dsb/halves.tsv.gz"; then echo "[$(stamp)] newds $ds: in the bucket"; return 0; fi
  bd="$PWD/.pixi/envs/default/bin/binner"
  rm -rf "$W/nd"; mkdir -p "$D/$ds" "$W/nd"
  : > "$W/nd/ref.fa"
  for s in ${list//,/ }; do
    get "$B/binner/runs/E070/asm/$s.contigs.fa.gz" "$W/nd/" || { echo "newds: no assembly for $s"; return 1; }
    gzip -dc "$W/nd/$s.contigs.fa.gz" >> "$W/nd/ref.fa" || return 1
    rm -f "$W/nd/$s.contigs.fa.gz"
  done
  "$RB/pigz" -p "$T" -c "$W/nd/ref.fa" > "$D/$ds/contigs.fna.gz" || return 1
  "$PY" - "$W/nd/ref.fa" "$D/$ds/contigs.fna.gz" "$list" > "$W/nd/concat.json" <<'PY' || return 1
import hashlib, json, sys
n = bp = 0
for line in open(sys.argv[1]):
    if line.startswith(">"):
        n += 1
    else:
        bp += len(line.strip())
h = hashlib.sha256()
with open(sys.argv[2], "rb") as fh:
    for b in iter(lambda: fh.read(1 << 24), b""):
        h.update(b)
print(json.dumps({"samples": sys.argv[3].split(","), "contigs": n, "bp": bp,
                  "sha256": {"contigs.fna.gz": h.hexdigest()}}))
PY
  echo "[$(stamp)] newds $ds: $(cat "$W/nd/concat.json")"
  t0=$(date +%s)
  "$RB/strobealign" -t "$T" -i -r 150 "$W/nd/ref.fa" > "$D/logs/newds-index.log" 2>&1 || return 1
  echo "[$(stamp)] newds index: $(( $(date +%s) - t0 )) s"
  for s in ${list//,/ }; do
    for r in 1 2; do get "$B/binner/reads/prjna820119/${s}_$r.fq.gz" "$W/nd/" || return 1; done
    t0=$(date +%s)
    "$RB/strobealign" -t "$T" --use-index -r 150 -U -N -1 --st 1.0 -M 200 "$W/nd/ref.fa" \
        "$W/nd/${s}_1.fq.gz" "$W/nd/${s}_2.fq.gz" 2> "$W/nd/$s.map.log" \
      | "$bd" depth sample --name "$s" --separator C --halves --out-prefix "$W/nd/$s" --threads 4 \
        > "$W/nd/$s.depth.log" 2>&1
    src=("${PIPESTATUS[@]}")
    rm -f "$W/nd/${s}_1.fq.gz" "$W/nd/${s}_2.fq.gz"
    echo "[$(stamp)] newds $s: pipe ${src[*]} after $(( $(date +%s) - t0 )) s"
    [ "$(echo "${src[*]}" | tr -d ' 0')" = "" ] || { tail -n 5 "$W/nd/$s.map.log" "$W/nd/$s.depth.log"; return 1; }
    depth_files="$depth_files $W/nd/$s.depth.tsv.gz"; half_files="$half_files $W/nd/$s.halves.tsv.gz"
  done
  "$bd" depth merge --out "$D/$ds/depth-sam.tsv.gz" $depth_files || return 1
  "$bd" depth merge --halves --out "$D/$ds/halves.tsv.gz" $half_files || return 1
  for f in contigs.fna.gz depth-sam.tsv.gz; do put "$D/$ds/$f" "$dsb/" || return 1; done
  put "$W/nd/concat.json" "$dsb/" && put "$D/$ds/halves.tsv.gz" "$dsb/" || return 1  # halves last: the done mark
  rm -rf "$W/nd"
}

STATUS=0
for step in "$@"; do
  if [ "$(left)" -le 15 ]; then echo "[$(stamp)] no time left for $step"; STATUS=1; continue; fi
  echo "[$(stamp)] step $step ($(left) min left)"
  IFS=: read -r name a b <<< "$step"
  case $name in
    prep) prep "$a" ;;
    sample) sample "$a" "$b" ;;
    checkm2) checkm2 "$a" ;;
    score) score "$a" ;;
    newds) newds "$a" "$b" ;;
    cm2dir) cm2dir "$a" ;;
    *) echo "unknown step $step"; false ;;
  esac
  rc=$?
  echo "[$(stamp)] step $step exit $rc after $(( ($(date +%s) - START) / 60 )) min"
  [ $rc = 0 ] || STATUS=1
done
for f in "$D"/logs/*.log; do put "$f" "$OUT/logs/$JOB/" ; done
exit $STATUS
