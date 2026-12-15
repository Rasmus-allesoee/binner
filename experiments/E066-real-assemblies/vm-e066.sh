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
# SITE is the gold-standard site's short name (marine, oral, ...).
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
  put() { mkdir -p "$(dirname "$2/x")" && cp "$1" "$2"; }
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

status=0
for step in "$@"; do
  IFS=: read -r kind a b c <<< "$step"
  echo "[$(stamp)] step $step ($(left) min left)"
  t0=$(date +%s)
  case "$kind" in
    asm) asm "$a" "$b" ;;
    label) label "$a" "$b" ;;
    coasm) coasm "$a" "$b" "$c" ;;
    *) echo "unknown step $step"; false ;;
  esac
  rc=$?
  echo "[$(stamp)] step $step exit $rc after $(( $(date +%s) - t0 )) s; $(tail -n 1 "$D/logs/memory.log" 2> /dev/null)"
  [ "$rc" -eq 0 ] || status=1
  for f in "$D"/logs/*.log; do put "$f" "$OUT/jobs/$JOB/" > /dev/null 2>&1; done
done
exit $status
