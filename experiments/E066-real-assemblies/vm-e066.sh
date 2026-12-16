#!/usr/bin/env bash
# E066 on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): real assemblies.
#
# Usage: bash vm-e066.sh BUDGET_MIN STEP [STEP ...]
# Steps run in the given order; each is logged, a finished step (its .json in the bucket) is
# fetched instead of repeated, and a failing step does not stop the others:
#   asm:SITE:SAMPLE      MEGAHIT 1.2.9 (default settings) on one sample's mirrored reads
#                        (binner/reads/SITE/SAMPLE.fq.gz, interleaved pairs); contigs renamed
#                        SAMPLE C<n> -> binner/runs/E066/SITE/asm/SAMPLE.contigs.fa.gz
#   label:SITE:SAMPLE    minimap2 of those contigs to the sample's gold-standard contigs, then
#                        label.py (truth) -> binner/runs/E066/SITE/labels/SAMPLE.*
#   coasm:SITE:S1,S2,..:NAME   MEGAHIT on the listed samples' reads pooled (a co-assembly);
#                        contigs renamed NAME_<n> -> binner/runs/E066/SITE/coasm/NAME.*
#   concat:SITE:S1,S2,..   the samples' contigs and truth concatenated into the real-assembly
#                        dataset -> binner/datasets/cami2-SITE-megahit/{contigs.fna.gz,truth.tsv}
#   (concat, ava and diag take an optional last field TAG: a subset dataset
#   cami2-SITE-megahit-TAG, with ava and diag outputs in binner/runs/E066/SITE/TAG/)
#   ava:SITE             minimap2 of that dataset's contigs to each other (-X: each pair once;
#                        cs tags; scores from 60, so overlaps from about 60 bp) ->
#                        binner/runs/E066/SITE/ava.paf.gz
#   diag:SITE            diagnose.py (truth) -> binner/runs/E066/SITE/diagnose-SITE.json; on
#                        marine with the reference positions of CAMI's mapping files
#   sweep:SITE[:TAG[:nosr]]   sweep.py (truth): tolerant linking at several eps, reach and piece
#                        purity -> binner/runs/E066/SITE[/TAG]/sweep-SITE[-TAG][-nosr].json; nosr:
#                        own-sample contigs over an end only vote (--no-sample-rules)
#   depth:SITE:S1,S2,..  D039's depth: each sample's reads (strobealign -M 200 SAM) through
#                        `binner depth sample`, then `binner depth merge` ->
#                        binner/datasets/cami2-SITE-megahit/depth-sam.tsv.gz
#   colabel:SITE:NAME    label.py for a co-assembly, against all samples' gold-standard contigs
#                        -> binner/datasets/cami2-SITE-coasm/{contigs.fna.gz,truth.tsv}
#   codepth:SITE:NAME:S1,S2,..   D039's depth of every sample against the co-assembly
#                        (no separator: one assembly) -> .../cami2-SITE-coasm/depth-sam.tsv.gz
#   split:DATASET        SemiBin2's split-contig depth (E047): contigs cut in halves, each
#                        sample's reads mapped with strobealign --aemb -R 6 ->
#                        binner/datasets/DATASET/split_depth/S<n>.tsv.gz
#   run:DATASET:CONFIG:LABEL   `binbench run` with the dataset's depth-sam.tsv.gz; the run
#                        folder and its run-log line -> binner/runs/E066/runs/DATASET/LABEL/
#   semibin2:DATASET     `binbench baseline --tool semibin2`, then `binbench eval` as
#                        E066-semibin2 (and -prerecluster), as E064 ran it
#   calib:DATASET        tolerant.calibrate on a dataset's contigs (truth-free) ->
#                        binner/runs/E066/calib/DATASET.json
#   pass:DATASET:BASE:NAME:LINKER[:KEY=VALUE]   pass66.py: the pooled pass of src/binner with
#                        LINKER (exact, or tolerant/EPS/HANG) and an optional config change on
#                        the logged run BASE's bins, scored and logged with `binbench eval` as
#                        E066-NAME
# SITE is the gold-standard site's short name (marine, oral, ...); DATASET a dataset id.
#
# Locally (a plumbing test): BINNER_BUCKET may be a folder instead of gs://..., and
# BINNER_DATA a scratch folder; tools come from the pixi `assembly` environment.
set -uo pipefail
BUDGET_MIN="${1:?usage: vm-e066.sh BUDGET_MIN STEP [STEP ...]}"; shift
D="${BINNER_DATA:?}"; B="${BINNER_BUCKET:?}"; OUT="$B/binner/runs/E066"; E=experiments/E066-real-assemblies
JOB="${BINNER_JOB_ID:-local}"
mkdir -p "$D/logs" "$D/work"
W="$D/work"
START=$(date +%s)
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
if [[ "$B" == gs://* ]]; then
  exists() { gcloud storage ls "$1" > /dev/null 2>&1; }
  get() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }
  put() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }
else
  exists() { [ -e "$1" ]; }
  get() { cp "$1" "$2"; }
  put() {  # a destination ending in / is a folder, as in the bucket
    if [[ "$2" == */ ]]; then mkdir -p "$2" && cp "$1" "$2"; else mkdir -p "$(dirname "$2")" && cp "$1" "$2"; fi
  }
fi
T=$(nproc 2> /dev/null || sysctl -n hw.ncpu)
MT="${MEGAHIT_THREADS:-$T}"  # MEGAHIT's osx-64 build crashes with several threads (local tests)
echo "threads $T; $(free -g 2> /dev/null | awk 'NR==2 {print $2 " GB"}')"
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m 2> /dev/null | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!
trap 'kill $SAMPLER 2> /dev/null' EXIT
pixi install --frozen -e assembly > /dev/null || { echo "FAIL: pixi install assembly"; exit 2; }
pixi install --frozen -e default > /dev/null || { echo "FAIL: pixi install default"; exit 2; }
BIN="$PWD/.pixi/envs/assembly/bin"; PY="$PWD/.pixi/envs/default/bin/python"
"$BIN/megahit" --version; "$BIN/minimap2" --version

peak() { sort -t= -k2 -n "$D/logs/memory.log" 2> /dev/null | awk -F'mem_used_mb=' '{split($2, a, " "); if (a[1] > m) m = a[1]} END {print m + 0}'; }

rename() {  # megahit contigs, prefix, out.fa.gz: ids PREFIX<n> in MEGAHIT's order
  awk -v p="$2" '/^>/ {print ">" p n++; next} {print}' "$1" | "$BIN/pigz" -p "$T" > "$3"
}

summary() {  # fasta.gz, seconds, json: contigs, bp, N50, longest
  "$PY" - "$1" "$2" > "$3" <<'PY'
import gzip, json, sys
import numpy as np
n, lengths = 0, []
with gzip.open(sys.argv[1], "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            if n:
                lengths.append(n)
            n = 0
        else:
            n += len(line.strip())
if n:
    lengths.append(n)
x = np.sort(np.array(lengths))[::-1]
n50 = int(x[np.searchsorted(np.cumsum(x), x.sum() / 2)]) if len(x) else 0
print(json.dumps({"contigs": len(x), "bp": int(x.sum()), "n50": n50, "longest": int(x[0]) if len(x) else 0,
                  "bp_ge_1kb": int(x[x >= 1000].sum()), "seconds": float(sys.argv[2])}))
PY
}

reads() {  # site sample -> local path
  local f="$W/$1-$2.fq.gz"
  [ -s "$f" ] || get "$B/binner/reads/$1/$2.fq.gz" "$f" || return 1
  echo "$f"
}

asm() {  # site sample
  local site=$1 s=$2 dest="$OUT/$1/asm" r t0 sec
  if exists "$dest/$s.json"; then echo "[$(stamp)] asm $site $s: in the bucket"; return 0; fi
  t0=$(date +%s); r=$(reads "$site" "$s") || return 1
  echo "[$(stamp)] reads fetched in $(( $(date +%s) - t0 )) s"
  rm -rf "$W/$site-$s.megahit"
  t0=$(date +%s)
  "$BIN/megahit" --12 "$r" -t "$MT" -m 0.85 -o "$W/$site-$s.megahit" > "$D/logs/asm-$site-$s.log" 2>&1 \
    || { tail -n 20 "$W/$site-$s.megahit/log" 2> /dev/null; return 1; }
  sec=$(( $(date +%s) - t0 ))
  rename "$W/$site-$s.megahit/final.contigs.fa" "${s}C" "$W/$s.contigs.fa.gz" || return 1
  summary "$W/$s.contigs.fa.gz" "$sec" "$W/$s.json" || return 1
  echo "asm $site $s: $(cat "$W/$s.json"); peak memory $(peak) MB"
  cp "$W/$site-$s.megahit/log" "$W/$s.megahit.log"
  put "$W/$s.contigs.fa.gz" "$dest/" && put "$W/$s.megahit.log" "$dest/" && put "$W/$s.json" "$dest/" \
    || return 1
  rm -rf "$W/$site-$s.megahit" "$r"
}

gsa() {  # site sample -> the sample's gold-standard contigs (fasta) and the site's truth
  local ds="cami2-$1" f
  mkdir -p "$D/$ds"
  for f in contigs.fna.gz truth.tsv; do
    [ -s "$D/$ds/$f" ] || get "$B/binner/datasets/$ds/$f" "$D/$ds/" || return 1
  done
  [ -s "$W/$1-$2.gsa.fa" ] || gzip -dc "$D/$ds/contigs.fna.gz" \
    | awk -v p=">$2C" '/^>/ {keep = (index($0, p) == 1)} keep' > "$W/$1-$2.gsa.fa" || return 1
}

label() {  # site sample
  local site=$1 s=$2 dest="$OUT/$1/labels" t0
  if exists "$dest/$s.json"; then echo "[$(stamp)] label $site $s: in the bucket"; return 0; fi
  [ -s "$W/$s.contigs.fa.gz" ] || get "$OUT/$site/asm/$s.contigs.fa.gz" "$W/" || return 1
  gsa "$site" "$s" || return 1
  t0=$(date +%s)
  "$BIN/minimap2" -t "$T" -c -x asm20 -s 100 --secondary=yes -N 10 "$W/$site-$s.gsa.fa" \
      "$W/$s.contigs.fa.gz" 2> "$D/logs/label-$site-$s.log" | "$BIN/pigz" -p 4 > "$W/$s.paf.gz" \
    || return 1
  echo "minimap2 $site $s: $(( $(date +%s) - t0 )) s"
  "$PY" "$E/label.py" "$W/$s.paf.gz" "$W/$s.contigs.fa.gz" "$D/cami2-$site/truth.tsv" "$s" "$W/$s" \
    || return 1
  for f in truth.tsv labels.tsv.gz paf.gz; do put "$W/$s.$f" "$dest/" || return 1; done
  put "$W/$s.json" "$dest/" || return 1
  rm -f "$W/$site-$s.gsa.fa"
}

coasm() {  # site samples(comma) name
  local site=$1 list=$2 name=$3 dest="$OUT/$1/coasm" files="" r t0 sec
  if exists "$dest/$name.json"; then echo "[$(stamp)] coasm $site $name: in the bucket"; return 0; fi
  for s in ${list//,/ }; do r=$(reads "$site" "$s") || return 1; files="$files,$r"; done
  rm -rf "$W/$site-$name.megahit"
  t0=$(date +%s)
  "$BIN/megahit" --12 "${files#,}" -t "$MT" -m 0.85 -o "$W/$site-$name.megahit" \
      > "$D/logs/coasm-$site-$name.log" 2>&1 \
    || { tail -n 20 "$W/$site-$name.megahit/log" 2> /dev/null; return 1; }
  sec=$(( $(date +%s) - t0 ))
  rename "$W/$site-$name.megahit/final.contigs.fa" "${name}_" "$W/$name.contigs.fa.gz" || return 1
  summary "$W/$name.contigs.fa.gz" "$sec" "$W/$name.json" || return 1
  echo "coasm $site $name ($list): $(cat "$W/$name.json"); peak memory $(peak) MB"
  cp "$W/$site-$name.megahit/log" "$W/$name.megahit.log"
  put "$W/$name.contigs.fa.gz" "$dest/" && put "$W/$name.megahit.log" "$dest/" \
    && put "$W/$name.json" "$dest/" || return 1
  rm -rf "$W/$site-$name.megahit"
}

real() {  # site [tag] -> the real-assembly dataset folder, fetched from the bucket if needed
  local ds="cami2-$1-megahit${2:+-$2}" f
  mkdir -p "$D/$ds"
  for f in contigs.fna.gz truth.tsv; do
    [ -s "$D/$ds/$f" ] || get "$B/binner/datasets/$ds/$f" "$D/$ds/" || return 1
  done
}

concat() {  # site samples(comma) [tag: a subset dataset cami2-SITE-megahit-TAG]
  local site=$1 ds="cami2-$1-megahit${3:+-$3}" s first=1
  local dsb="$B/binner/datasets/$ds"
  if exists "$dsb/concat.json"; then echo "[$(stamp)] concat $site: in the bucket"; return 0; fi
  mkdir -p "$D/$ds"
  : > "$W/concat.fa"; : > "$D/$ds/truth.tsv"
  for s in ${2//,/ }; do
    [ -s "$W/$s.contigs.fa.gz" ] || get "$OUT/$site/asm/$s.contigs.fa.gz" "$W/" || return 1
    [ -s "$W/$s.truth.tsv" ] || get "$OUT/$site/labels/$s.truth.tsv" "$W/" || return 1
    gzip -dc "$W/$s.contigs.fa.gz" >> "$W/concat.fa" || return 1
    if [ "$first" = 1 ]; then cat "$W/$s.truth.tsv"; else tail -n +2 "$W/$s.truth.tsv"; fi \
      >> "$D/$ds/truth.tsv"
    first=0
  done
  "$BIN/pigz" -p "$T" -c "$W/concat.fa" > "$D/$ds/contigs.fna.gz" || return 1
  "$PY" - "$W/concat.fa" "$D/$ds/truth.tsv" "$D/$ds/contigs.fna.gz" "$2" > "$W/concat.json" <<'PY' || return 1
import hashlib, json, sys
ids = [l[1:].split()[0] for l in open(sys.argv[1]) if l.startswith(">")]
rows = [l.split("\t")[0] for l in open(sys.argv[2])][1:]
if ids != rows:
    raise SystemExit("contigs and truth are not in the same order")
labelled = sum(1 for l in open(sys.argv[2]) if l.split("\t")[1])
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()
print(json.dumps({"samples": sys.argv[4].split(","), "contigs": len(ids), "labelled": labelled - 1,
                  "sha256": {"contigs.fna.gz": sha(sys.argv[3]), "truth.tsv": sha(sys.argv[2])}}))
PY
  echo "concat $site: $(cat "$W/concat.json")"
  put "$D/$ds/contigs.fna.gz" "$dsb/" && put "$D/$ds/truth.tsv" "$dsb/" && put "$W/concat.json" "$dsb/" \
    || return 1
  rm -f "$W/concat.fa"
}

ava() {  # site [tag]
  local site=$1 ds="cami2-$1-megahit${2:+-$2}" o="$OUT/$1${2:+/$2}" t0
  if exists "$o/ava.json"; then echo "[$(stamp)] ava $site ${2:-}: in the bucket"; return 0; fi
  real "$site" "${2:-}" || return 1
  t0=$(date +%s)
  "$BIN/minimap2" -t "$T" -c --cs -x asm20 -s 60 -m 30 -X -N 50 -p 0.1 -I 400g "$D/$ds/contigs.fna.gz" \
      "$D/$ds/contigs.fna.gz" 2> "$D/logs/ava-$site.log" | "$BIN/pigz" -p 4 > "$W/$site.ava.paf.gz" \
    || return 1
  echo "{\"seconds\": $(( $(date +%s) - t0 )), \"bytes\": $(wc -c < "$W/$site.ava.paf.gz")}" > "$W/ava.json"
  echo "ava $site: $(cat "$W/ava.json"); peak memory $(peak) MB"
  put "$W/$site.ava.paf.gz" "$o/ava.paf.gz" && put "$W/ava.json" "$o/" || return 1
}

diag() {  # site [tag]
  local site=$1 ds="cami2-$1-megahit${2:+-$2}" o="$OUT/$1${2:+/$2}" name="$1${2:+-$2}" extra=()
  real "$site" "${2:-}" || return 1
  [ -s "$W/$site.ava.paf.gz" ] || get "$o/ava.paf.gz" "$W/$site.ava.paf.gz" || return 1
  mkdir -p "$W/$site-labels"
  if [[ "$B" == gs://* ]]; then
    gcloud storage cp "$OUT/$site/labels/*.labels.tsv.gz" "$W/$site-labels/" > /dev/null 2>&1 || return 1
  else
    cp "$OUT/$site/labels/"*.labels.tsv.gz "$W/$site-labels/" || return 1
  fi
  if [ "$site" = marine ]; then
    mkdir -p "$W/marine-mappings" "$W/marine-pafs"
    gcloud storage cp "$B/binner/datasets/cami2-marine/mappings/*" "$W/marine-mappings/" > /dev/null 2>&1 \
      || return 1
    gcloud storage cp "$OUT/marine/labels/*.paf.gz" "$W/marine-pafs/" > /dev/null 2>&1 || return 1
    extra=(--mappings "$W/marine-mappings" --label-pafs "$W/marine-pafs")
  fi
  "$PY" "$E/diagnose.py" "$name" "$D/$ds/contigs.fna.gz" "$W/$site-labels" "$W/$site.ava.paf.gz" \
    --threads "$T" ${extra[@]+"${extra[@]}"} || return 1
  put "$E/diagnose-$name.json" "$o/" || return 1
}

sweep() {  # site [tag [nosr]]
  local site=$1 ds="cami2-$1-megahit${2:+-$2}" o="$OUT/$1${2:+/$2}" name="$1${2:+-$2}${3:+-$3}" extra=()
  [ "${3:-}" = nosr ] && extra=(--no-sample-rules --eps 0.01,0.02,0.03,0.05,0.08)
  real "$site" "${2:-}" || return 1
  mkdir -p "$W/$site-labels"
  if [[ "$B" == gs://* ]]; then
    gcloud storage cp "$OUT/$site/labels/*.labels.tsv.gz" "$W/$site-labels/" > /dev/null 2>&1 || return 1
  else
    cp "$OUT/$site/labels/"*.labels.tsv.gz "$W/$site-labels/" || return 1
  fi
  "$PY" "$E/sweep.py" "$name" "$D/$ds/contigs.fna.gz" "$W/$site-labels" --threads "$T" \
    ${extra[@]+"${extra[@]}"} || return 1
  put "$E/sweep-$name.json" "$o/" || return 1
}

depth() {  # site samples(comma) [dataset separator]: D039's `sam` depth of every sample
  local site=$1 ds="${3:-cami2-$1-megahit}" sep="${4-C}" s t0 files=""
  local dsb="$B/binner/datasets/$ds" sb rg bd
  if exists "$dsb/depth-sam.tsv.gz"; then echo "[$(stamp)] depth $site: in the bucket"; return 0; fi
  pixi install --frozen -e prep > /dev/null && pixi install --frozen -e metabuli > /dev/null || return 1
  sb="$PWD/.pixi/envs/prep/bin/strobealign"; rg="$PWD/.pixi/envs/metabuli/bin/rapidgzip"
  bd="$PWD/.pixi/envs/default/bin/binner"
  if [ ! -s "$D/$ds/contigs.fna.gz" ]; then
    mkdir -p "$D/$ds"; get "$dsb/contigs.fna.gz" "$D/$ds/" || return 1
  fi
  gzip -dc "$D/$ds/contigs.fna.gz" > "$W/ref.fa" || return 1
  t0=$(date +%s)
  "$sb" -t "$T" -i -r 150 "$W/ref.fa" > "$D/logs/index-$site.log" 2>&1 || return 1
  echo "index $site: $(( $(date +%s) - t0 )) s"
  for s in ${2//,/ }; do
    if exists "$OUT/$site/depth-$ds/$s.json"; then
      get "$OUT/$site/depth-$ds/$s.depth.tsv.gz" "$W/" || return 1
    else
      t0=$(date +%s)
      gcloud storage cat "$B/binner/reads/$site/$s.fq.gz" 2> "$W/$s.cat.log" \
        | "$rg" -d -c -P 4 2> "$W/$s.rg.log" \
        | "$sb" -t "$T" --use-index -r 150 -p -U -N -1 --st 1.0 -M 200 "$W/ref.fa" - 2> "$W/$s.map.log" \
        | "$bd" depth sample --name "$s" ${sep:+--separator "$sep"} --out-prefix "$W/$s" --threads 4 \
            > "$W/$s.depth.log" 2>&1
      local rc=("${PIPESTATUS[@]}")
      echo "[$(stamp)] depth $site $s: pipe ${rc[*]} after $(( $(date +%s) - t0 )) s"
      [ "${rc[*]}" = "0 0 0 0" ] || return 1
      for f in depth.tsv.gz map.log depth.log json; do put "$W/$s.$f" "$OUT/$site/depth-$ds/" || return 1; done
    fi
    files="$files $W/$s.depth.tsv.gz"
  done
  "$bd" depth merge --out "$D/$ds/depth-sam.tsv.gz" $files || return 1
  put "$D/$ds/depth-sam.tsv.gz" "$dsb/" || return 1
  rm -f "$W/ref.fa" "$W"/ref.fa.*
}

colabel() {  # site name: a co-assembly labelled against all samples' gold-standard contigs
  local site=$1 name=$2 ds="cami2-$1-coasm" dsb="$B/binner/datasets/cami2-$1-coasm" t0
  if exists "$dsb/truth.tsv"; then echo "[$(stamp)] colabel $site: in the bucket"; return 0; fi
  [ -s "$W/$name.contigs.fa.gz" ] || get "$OUT/$site/coasm/$name.contigs.fa.gz" "$W/" || return 1
  local gds="cami2-$site" f
  mkdir -p "$D/$gds" "$D/$ds"
  for f in contigs.fna.gz truth.tsv; do
    [ -s "$D/$gds/$f" ] || get "$B/binner/datasets/$gds/$f" "$D/$gds/" || return 1
  done
  t0=$(date +%s)
  "$BIN/minimap2" -t "$T" -c -x asm20 -s 100 --secondary=yes -N 10 -I 400g "$D/$gds/contigs.fna.gz" \
      "$W/$name.contigs.fa.gz" 2> "$D/logs/colabel-$site.log" | "$BIN/pigz" -p 4 > "$W/$name.paf.gz" \
    || return 1
  echo "minimap2 $site $name: $(( $(date +%s) - t0 )) s"
  "$PY" "$E/label.py" "$W/$name.paf.gz" "$W/$name.contigs.fa.gz" "$D/$gds/truth.tsv" all "$W/$name" \
    || return 1
  cp "$W/$name.truth.tsv" "$D/$ds/truth.tsv"; cp "$W/$name.contigs.fa.gz" "$D/$ds/contigs.fna.gz"
  put "$W/$name.labels.tsv.gz" "$OUT/$site/coasm/" && put "$W/$name.json" "$OUT/$site/coasm/$name.label.json" \
    && put "$D/$ds/contigs.fna.gz" "$dsb/" && put "$D/$ds/truth.tsv" "$dsb/" || return 1
}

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

log_run() {  # dataset label dest: the label's last run-log line, its run folder, uploaded
  local ds=$1 label=$2 dest=$3 line="$D/logs/$2-$1.jsonl" run_id
  "$PY" -c '
import json, sys
rows = [json.loads(x) for x in open(sys.argv[1])]
rows = [r for r in rows if r.get("label") == sys.argv[2] and r.get("dataset") == sys.argv[3]]
print(json.dumps(rows[-1], sort_keys=True))' "$RES/runs.jsonl" "$label" "$ds" > "$line" || return 1
  run_id=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$line")
  if [ -d "$RUNS/$run_id" ]; then
    if [[ "$B" == gs://* ]]; then gcloud storage cp -r "$RUNS/$run_id" "$dest/" > /dev/null 2>&1 || return 1
    else mkdir -p "$dest" && cp -r "$RUNS/$run_id" "$dest/" || return 1; fi
  fi
  put "$line" "$dest/run.jsonl" || return 1
  echo "$label on $ds: $run_id $(grep -o '"nc": [0-9]*' "$line" | head -2 | tr '\n' ' ')"
}

fetch_run() {  # dataset label: a logged run from the bucket, into the run log and runs folder
  local ds=$1 label=$2 dest="$OUT/runs/$1/$2" run_id
  exists "$dest/run.jsonl" || return 1
  get "$dest/run.jsonl" "$D/logs/$label-$ds.jsonl" || return 1
  run_id=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$label-$ds.jsonl")
  if [ ! -d "$RUNS/$run_id" ]; then
    if [[ "$B" == gs://* ]]; then gcloud storage cp -r "$dest/$run_id" "$RUNS/" > /dev/null 2>&1
    else cp -r "$dest/$run_id" "$RUNS/"; fi
  fi
  grep -q "$run_id" "$RES/runs.jsonl" || cat "$D/logs/$label-$ds.jsonl" >> "$RES/runs.jsonl"
  echo "fetched $label on $ds ($run_id)"
}

split_depth() {  # dataset: SemiBin2's split-contig depth
  local ds=$1 dsb="$B/binner/datasets/$1" s t0 samples sb rg
  if exists "$dsb/split_depth/done"; then echo "[$(stamp)] split $ds: in the bucket"; return 0; fi
  pixi install --frozen -e prep > /dev/null && pixi install --frozen -e metabuli > /dev/null || return 1
  sb="$PWD/.pixi/envs/prep/bin/strobealign"; rg="$PWD/.pixi/envs/metabuli/bin/rapidgzip"
  dataset "$ds" contigs.fna.gz || return 1
  "$PY" -c 'import sys; from pathlib import Path; from binbench.prepare import split_contigs
split_contigs(Path(sys.argv[1]), Path(sys.argv[2]))' "$D/$ds/contigs.fna.gz" "$W/split.fa" || return 1
  "$sb" -t "$T" -i -r 150 "$W/split.fa" > "$D/logs/split-index.log" 2>&1 || return 1
  samples=$(gzip -dc "$D/$ds/contigs.fna.gz" | awk -F'C' '/^>/ {sub(/^>/, "", $1); if (!seen[$1]++) printf "%s ", $1}')
  local site="${ds#cami2-}"; site="${site%%-*}"
  mkdir -p "$W/split_depth"
  for s in $samples; do
    t0=$(date +%s)
    gcloud storage cat "$B/binner/reads/$site/$s.fq.gz" 2> /dev/null | "$rg" -d -c -P 4 2> /dev/null \
      | "$sb" -t "$T" --use-index -r 150 -R 6 -p --aemb "$W/split.fa" - 2> "$D/logs/split-$s.log" \
      | gzip > "$W/split_depth/$s.tsv.gz"
    local rc=("${PIPESTATUS[@]}")
    echo "[$(stamp)] split depth $ds $s: ${rc[*]} after $(( $(date +%s) - t0 )) s"
    [ "${rc[*]}" = "0 0 0 0" ] || return 1
    put "$W/split_depth/$s.tsv.gz" "$dsb/split_depth/" || return 1
  done
  echo done > "$W/split_depth/done"; put "$W/split_depth/done" "$dsb/split_depth/" || return 1
  rm -f "$W/split.fa" "$W"/split.fa.*
}

run_v0() {  # dataset config label
  local ds=$1 config=$2 label=$3 dest="$OUT/runs/$1/$3" before
  if fetch_run "$ds" "$label"; then return 0; fi
  dataset "$ds" contigs.fna.gz truth.tsv depth-sam.tsv.gz && refs || return 1
  before=$(wc -l < "$RES/runs.jsonl")
  timeout "$(( $(left) - 10 ))m" pixi run binbench run --dataset "$ds" --config "configs/$config.yaml" \
    --depth "$D/$ds/depth-sam.tsv.gz" --label "$label" --threads "$T" > "$D/logs/run-$label-$ds.log" 2>&1 \
    || { tail -n 20 "$D/logs/run-$label-$ds.log"; return 1; }
  [ "$(wc -l < "$RES/runs.jsonl")" -gt "$before" ] || return 1
  log_run "$ds" "$label" "$dest"
}

semibin2() {  # dataset
  local ds=$1 out="$D/out/semibin2-$1" dest="$OUT/runs/$1/semibin2" kind
  if exists "$dest/done"; then fetch_run "$ds" E066-semibin2; return 0; fi
  dataset "$ds" contigs.fna.gz truth.tsv depth-sam.tsv.gz && refs || return 1
  mkdir -p "$D/$ds/split_depth"
  if [[ "$B" == gs://* ]]; then
    gcloud storage cp "$B/binner/datasets/$ds/split_depth/*.tsv.gz" "$D/$ds/split_depth/" > /dev/null 2>&1 || return 1
  fi
  pixi install --frozen -e semibin2 > /dev/null || return 1
  timeout "$(( $(left) - 20 ))m" pixi run binbench baseline --tool semibin2 --dataset "$ds" --out "$out" \
    --threads "$T" > "$D/logs/semibin2-$ds.log" 2>&1 || { tail -n 20 "$D/logs/semibin2-$ds.log"; return 1; }
  for kind in "" _prerecluster; do
    pixi run binbench eval --dataset "$ds" --bins "$out/bins$kind.tsv" --tool-meta "$out/baseline.json" \
      --label "E066-semibin2${kind//_/-}" > "$D/logs/eval-semibin2$kind-$ds.log" 2>&1 || return 1
    log_run "$ds" "E066-semibin2${kind//_/-}" "$OUT/runs/$ds/E066-semibin2${kind//_/-}" || return 1
  done
  for f in bins.tsv bins_prerecluster.tsv baseline.json; do put "$out/$f" "$dest/" || return 1; done
  echo done > "$out/done"; put "$out/done" "$dest/"
}

calib() {  # dataset
  local ds=$1
  exists "$OUT/calib/$ds.json" && { echo "[$(stamp)] calib $ds: in the bucket"; return 0; }
  dataset "$ds" contigs.fna.gz || return 1
  "$PY" -c 'import json, sys, time
sys.path.insert(0, sys.argv[3]); sys.path.insert(0, "src")
import tolerant
from binner import link
t0 = time.time(); c = link.read_contigs(sys.argv[1], "C"); t1 = time.time()
r = tolerant.calibrate(c, threads=int(sys.argv[4]))
r |= {"dataset": sys.argv[2], "read_seconds": round(t1 - t0, 1), "seconds": round(time.time() - t1, 1)}
print(json.dumps(r)); open(sys.argv[5], "w").write(json.dumps(r) + "\n")' \
    "$D/$ds/contigs.fna.gz" "$ds" "$E" "$T" "$W/calib-$ds.json" || return 1
  put "$W/calib-$ds.json" "$OUT/calib/$ds.json" || return 1
}

pass66() {  # dataset base-label name linker [KEY=VALUE]
  local ds=$1 base=$2 name=$3 linker=$4 key=${5:-} dest="$OUT/runs/$1/E066-$3" out="$D/out/pass-$1-$3"
  if fetch_run "$ds" "E066-$name"; then return 0; fi
  fetch_run "$ds" "$base" > /dev/null || { echo "no logged $base on $ds"; return 1; }
  dataset "$ds" contigs.fna.gz truth.tsv depth-sam.tsv.gz && refs || return 1
  timeout "$(( $(left) - 10 ))m" "$PY" "$E/pass66.py" "$ds" "$base" "$linker" "$out" --threads "$T" \
    ${key:+"$key"} > "$D/logs/pass-$name-$ds.log" 2>&1 || { tail -n 20 "$D/logs/pass-$name-$ds.log"; return 1; }
  tail -n 3 "$D/logs/pass-$name-$ds.log"
  pixi run binbench eval --dataset "$ds" --bins "$out/bins.tsv" --label "E066-$name" \
    > "$D/logs/eval-$name-$ds.log" 2>&1 || return 1
  for f in bins.tsv pooled.tsv stats.json; do put "$out/$f" "$dest/" || return 1; done
  log_run "$ds" "E066-$name" "$dest"
}

status=0
for step in "$@"; do
  IFS=: read -r kind a b c <<< "$step"
  echo "[$(stamp)] step $step ($(left) min left)"
  t0=$(date +%s)
  case "$kind" in
    asm) asm "$a" "$b" ;;
    label) label "$a" "$b" ;;
    coasm) coasm "$a" "$b" "$c" ;;
    concat) concat "$a" "$b" "$c" ;;
    ava) ava "$a" "$b" ;;
    diag) diag "$a" "$b" ;;
    sweep) sweep "$a" "$b" "$c" ;;
    depth) depth "$a" "$b" ;;
    colabel) colabel "$a" "$b" ;;
    codepth) depth "$a" "$c" "cami2-$a-coasm" "" ;;
    split) split_depth "$a" ;;
    run) run_v0 "$a" "$b" "$c" ;;
    semibin2) semibin2 "$a" ;;
    pass) IFS=: read -r _ a b c d e <<< "$step"; pass66 "$a" "$b" "$c" "$d" "$e" ;;
    calib) calib "$a" ;;
    *) echo "unknown step $step"; false ;;
  esac
  rc=$?
  echo "[$(stamp)] step $step exit $rc after $(( $(date +%s) - t0 )) s; $(tail -n 1 "$D/logs/memory.log" 2> /dev/null)"
  [ "$rc" -eq 0 ] || status=1
  for f in "$D"/logs/*.log; do put "$f" "$OUT/jobs/$JOB/" > /dev/null 2>&1; done
done
exit $status
