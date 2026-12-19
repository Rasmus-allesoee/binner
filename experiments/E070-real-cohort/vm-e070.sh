#!/usr/bin/env bash
# E070 on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): a real human-gut cohort
# (PRJNA820119), assembled per sample and scored with CheckM2.
#
# Usage: bash vm-e070.sh BUDGET_MIN STEP [STEP ...]
# Steps run in order; a finished step (its result in the bucket) is fetched or skipped, not
# repeated, and a failing step does not stop the others:
#   fetch:RUN:NAME     the run from NCBI's SRA mirror on AWS (s3 sra-pub-run-odp; EBI's hosts
#                      throttle this VM: HTTPS refused, FTP corrupt or refused, jobs
#                      20261218t143735z and 20261218t144230z), fasterq-dump, a check that its
#                      bases equal ENA's base count (runs70.tsv), then fastp (-q 20 --length_required 100 --low_complexity_filter, Han et al.
#                      2025, with --detect_adapter_for_pe) -> binner/reads/prjna820119/
#                      NAME_1.fq.gz, NAME_2.fq.gz, NAME.fastp.json; the raw files are not kept
#   asm:NAME           MEGAHIT 1.2.9 (default settings) on NAME's trimmed pairs; contigs renamed
#                      NAME C<n> -> binner/runs/E070/asm/NAME.{contigs.fa.gz,json,megahit.log}
#   concat:N1,N2,..    the samples' contigs -> binner/datasets/DS/contigs.fna.gz (+ concat.json)
#   depth:N1,N2,..     D039's sam depth (strobealign -M 200, `binner depth sample`, merge)
#                      -> binner/datasets/DS/depth-sam.tsv.gz
#   split:N1,N2,..     SemiBin2's split-contig depth (E047: contig halves, strobealign --aemb
#                      -R 6) -> binner/datasets/DS/split_depth/
#   checkm2db          the CheckM2 database (the bucket's copy in binner/refs/checkm2/, else
#                      Zenodo record 14897628, md5 checked, then copied there), then
#                      `checkm2 testrun` with it
#   run:CONFIG:LABEL   `binbench run` (CheckM2-scored); the run folder and its run-log line ->
#                      binner/runs/E070/runs/LABEL/
#   baseline:TOOL:LABEL  `binbench baseline`, then `binbench eval` of its bins as LABEL (SemiBin2
#                      also LABEL-prerecluster) -> binner/runs/E070/runs/LABEL/
#   metabuli           E069's step: Metabuli 1.2.0 + GTDB R226 on every contig >= 500 bp
#                      -> binner/datasets/DS/taxonomy/metabuli-gtdb226-taxa.tsv.gz
#   tsplit:BASE:CONFIG:LABEL  the product's taxonomy split (binner.taxonomy.split_bins, as
#                      `binner run` applies it) with CONFIG on the logged run BASE's bins, then
#                      `binbench eval` as LABEL
#   species:L1,L2,..   species70.py: the logged runs' NC bins clustered into species with skani
#                      -> binner/runs/E070/species.json (the first label is the reference)
#   miss:REF,L1,..     miss70.py: where REF's bins put the genomes each other run recovers as NC
#                      -> binner/runs/E070/miss.json
#   cand:REF:OURS      cand70.py: is an NC version of each of REF's NC genomes that OURS misses
#                      in OURS's candidate pool (CheckM2 on the closest candidates)
#                      -> binner/runs/E070/cand.json
# DS is prjna820119-megahit. There is no truth: CheckM2 scores every binning.
set -uo pipefail
BUDGET_MIN="${1:?usage: vm-e070.sh BUDGET_MIN STEP [STEP ...]}"; shift
D="${BINNER_DATA:?}"; B="${BINNER_BUCKET:?}"; OUT="$B/binner/runs/E070"; E=experiments/E070-real-cohort
DS=prjna820119-megahit; SITE=prjna820119; DSB="$B/binner/datasets/$DS"
JOB="${BINNER_JOB_ID:-local}"
mkdir -p "$D/logs" "$D/work"
W="$D/work"
START=$(date +%s)
stamp() { date -u +%FT%TZ; }
left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
exists() { gcloud storage ls "$1" > /dev/null 2>&1; }
get() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }
put() { gcloud storage cp "$1" "$2" > /dev/null 2>&1; }
T=$(nproc)
echo "threads $T; $(free -g | awk 'NR==2 {print $2 " GB"}'); budget $BUDGET_MIN min"
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!
trap 'kill $SAMPLER 2> /dev/null' EXIT
for env in default assembly metabuli; do
  pixi install --frozen -e "$env" > /dev/null || { echo "FAIL: pixi install $env"; exit 2; }
done
BIN="$PWD/.pixi/envs/assembly/bin"; PY="$PWD/.pixi/envs/default/bin/python"
MB="$PWD/.pixi/envs/metabuli/bin"
RES="$D/results"; RUNS="$D/runs"
mkdir -p "$RES" "$RUNS/cache"
export BINNER_RESULTS="$RES" BINNER_RUNS="$RUNS" NUMBA_CACHE_DIR="$D/numba"
[ -s "$RES/runs.jsonl" ] || cp results/runs.jsonl "$RES/runs.jsonl"

peak() { awk -F'mem_used_mb=' '{split($2, a, " "); if (a[1] > m) m = a[1]} END {print m + 0}' "$D/logs/memory.log"; }

summary() {  # fasta.gz, seconds, json: contigs, bp, N50, longest, bp in contigs >= 1 kb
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
                  "contigs_ge_1kb": int((x >= 1000).sum()), "bp_ge_1kb": int(x[x >= 1000].sum()),
                  "seconds": float(sys.argv[2])}))
PY
}

reads() {  # sample -> the trimmed pair, fetched from the bucket if needed (prints two paths)
  local s=$1 m
  for m in 1 2; do
    [ -s "$W/${s}_$m.fq.gz" ] || get "$B/binner/reads/$SITE/${s}_$m.fq.gz" "$W/" || return 1
  done
  echo "$W/${s}_1.fq.gz $W/${s}_2.fq.gz"
}

fetch() {  # SRA run, sample name
  local run=$1 s=$2 dest="$B/binner/reads/$SITE" t0 want got
  if exists "$dest/$s.fastp.json"; then echo "[$(stamp)] fetch $s: in the bucket"; return 0; fi
  want=$(awk -F'\t' -v r="$run" '$1 == r {print $4}' "$E/runs70.tsv")
  [ -n "$want" ] || { echo "$run is not in runs70.tsv"; return 1; }
  rm -rf "$W/sra"; mkdir -p "$W/sra/tmp"
  t0=$(date +%s)
  timeout 60m "$MB/aria2c" -x 8 -s 8 -k 64M --max-tries=20 --retry-wait=15 --console-log-level=warn \
    --auto-file-renaming=false --allow-overwrite=true -d "$W/sra" -o "$run" \
    "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" > "$D/logs/fetch-$s.log" 2>&1 \
    || { tail -n 5 "$D/logs/fetch-$s.log"; return 1; }
  echo "[$(stamp)] fetch $s ($run): $(du -h "$W/sra/$run" | cut -f1) in $(( $(date +%s) - t0 )) s"
  t0=$(date +%s)
  ( cd "$W/sra" && timeout 60m "$BIN/fasterq-dump" --split-3 --threads "$T" --temp "$W/sra/tmp" -O "$W/sra" \
      "./$run" ) >> "$D/logs/fetch-$s.log" 2>&1 || { tail -n 10 "$D/logs/fetch-$s.log"; return 1; }
  rm -f "$W/sra/$run"
  [ -s "$W/sra/${run}_1.fastq" ] && [ -s "$W/sra/${run}_2.fastq" ] || { ls -l "$W/sra"; return 1; }
  echo "fasterq-dump $s: $(( $(date +%s) - t0 )) s; $(ls "$W/sra" | tr '\n' ' ')"
  t0=$(date +%s)
  "$BIN/fastp" -i "$W/sra/${run}_1.fastq" -I "$W/sra/${run}_2.fastq" -o "$W/${s}_1.fq.gz" -O "$W/${s}_2.fq.gz" \
    -q 20 --length_required 100 --low_complexity_filter --detect_adapter_for_pe -w "$(( T < 16 ? T : 16 ))" \
    -j "$W/$s.fastp.json" -h "$W/$s.fastp.html" > "$D/logs/fastp-$s.log" 2>&1 \
    || { tail -n 20 "$D/logs/fastp-$s.log"; return 1; }
  rm -rf "$W/sra"
  got=$("$PY" - "$W/$s.fastp.json" <<'PY'
import json, sys
s = json.load(open(sys.argv[1]))["summary"]
b, a = s["before_filtering"], s["after_filtering"]
gb = "total_bases"
print(b[gb])
print(f"fastp: {b[gb] / 1e9:.2f} -> {a[gb] / 1e9:.2f} Gbp, {b['total_reads']} -> {a['total_reads']} reads",
      file=sys.stderr)
PY
)
  [ "$got" = "$want" ] || { echo "$run: $got bases from SRA, ENA lists $want"; return 1; }
  echo "bases equal ENA's base count ($want)"
  echo "fastp $s: $(( $(date +%s) - t0 )) s"
  for f in "${s}_1.fq.gz" "${s}_2.fq.gz" "$s.fastp.html" "$s.fastp.json"; do  # the json last: the done mark
    put "$W/$f" "$dest/" || return 1
  done
}

asm() {  # sample
  local s=$1 dest="$OUT/asm" r t0 sec
  if exists "$dest/$s.json"; then echo "[$(stamp)] asm $s: in the bucket"; return 0; fi
  r=($(reads "$s")) || return 1
  rm -rf "$W/$s.megahit"
  t0=$(date +%s)
  timeout "$(( $(left) - 10 ))m" "$BIN/megahit" -1 "${r[0]}" -2 "${r[1]}" -t "$T" -m 0.85 -o "$W/$s.megahit" \
    > "$D/logs/asm-$s.log" 2>&1 || { tail -n 20 "$W/$s.megahit/log" 2> /dev/null; return 1; }
  sec=$(( $(date +%s) - t0 ))
  awk -v p="${s}C" '/^>/ {print ">" p n++; next} {print}' "$W/$s.megahit/final.contigs.fa" \
    | "$BIN/pigz" -p "$T" > "$W/$s.contigs.fa.gz" || return 1
  summary "$W/$s.contigs.fa.gz" "$sec" "$W/$s.json" || return 1
  echo "asm $s: $(cat "$W/$s.json"); peak memory $(peak) MB"
  cp "$W/$s.megahit/log" "$W/$s.megahit.log"
  for f in contigs.fa.gz megahit.log json; do put "$W/$s.$f" "$dest/" || return 1; done
  rm -rf "$W/$s.megahit"
}

concat() {  # samples(comma)
  local s
  if exists "$DSB/concat.json"; then echo "[$(stamp)] concat: in the bucket"; return 0; fi
  mkdir -p "$D/$DS"
  : > "$W/concat.fa"
  for s in ${1//,/ }; do
    [ -s "$W/$s.contigs.fa.gz" ] || get "$OUT/asm/$s.contigs.fa.gz" "$W/" || return 1
    gzip -dc "$W/$s.contigs.fa.gz" >> "$W/concat.fa" || return 1
  done
  "$BIN/pigz" -p "$T" -c "$W/concat.fa" > "$D/$DS/contigs.fna.gz" || return 1
  "$PY" - "$W/concat.fa" "$D/$DS/contigs.fna.gz" "$1" > "$W/concat.json" <<'PY' || return 1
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
  echo "concat: $(cat "$W/concat.json")"
  put "$D/$DS/contigs.fna.gz" "$DSB/" && put "$W/concat.json" "$DSB/" || return 1
  rm -f "$W/concat.fa"
}

dataset() {  # files of the dataset (paths below it, folders kept), fetched into $D/$DS/
  local f
  for f in "$@"; do
    mkdir -p "$(dirname "$D/$DS/$f")"
    [ -s "$D/$DS/$f" ] || get "$DSB/$f" "$D/$DS/$f" || return 1
  done
}

depth() {  # samples(comma): D039's sam depth of every sample against all samples' contigs
  local s t0 files="" sb bd r
  if exists "$DSB/depth-sam.tsv.gz"; then echo "[$(stamp)] depth: in the bucket"; return 0; fi
  pixi install --frozen -e prep > /dev/null || return 1
  sb="$PWD/.pixi/envs/prep/bin/strobealign"; bd="$PWD/.pixi/envs/default/bin/binner"
  dataset contigs.fna.gz || return 1
  gzip -dc "$D/$DS/contigs.fna.gz" > "$W/ref.fa" || return 1
  t0=$(date +%s)
  "$sb" -t "$T" -i -r 150 "$W/ref.fa" > "$D/logs/index.log" 2>&1 || return 1
  echo "index: $(( $(date +%s) - t0 )) s"
  for s in ${1//,/ }; do
    if exists "$OUT/depth/$s.json"; then
      get "$OUT/depth/$s.depth.tsv.gz" "$W/" || return 1
    else
      r=($(reads "$s")) || return 1
      t0=$(date +%s)
      "$sb" -t "$T" --use-index -r 150 -U -N -1 --st 1.0 -M 200 "$W/ref.fa" "${r[0]}" "${r[1]}" 2> "$W/$s.map.log" \
        | "$bd" depth sample --name "$s" --separator C --out-prefix "$W/$s" --threads 4 > "$W/$s.depth.log" 2>&1
      local rc=("${PIPESTATUS[@]}")
      echo "[$(stamp)] depth $s: pipe ${rc[*]} after $(( $(date +%s) - t0 )) s"
      [ "${rc[*]}" = "0 0" ] || { tail -n 5 "$W/$s.map.log" "$W/$s.depth.log"; return 1; }
      for f in depth.tsv.gz map.log depth.log json; do put "$W/$s.$f" "$OUT/depth/" || return 1; done
    fi
    files="$files $W/$s.depth.tsv.gz"
  done
  "$bd" depth merge --out "$D/$DS/depth-sam.tsv.gz" $files || return 1
  put "$D/$DS/depth-sam.tsv.gz" "$DSB/" || return 1
  rm -f "$W/ref.fa" "$W"/ref.fa.*
}

split_depth() {  # samples(comma): SemiBin2's split-contig depth
  local s t0 sb r
  if exists "$DSB/split_depth/done"; then echo "[$(stamp)] split depth: in the bucket"; return 0; fi
  pixi install --frozen -e prep > /dev/null || return 1
  sb="$PWD/.pixi/envs/prep/bin/strobealign"
  dataset contigs.fna.gz || return 1
  "$PY" -c 'import sys; from pathlib import Path; from binbench.prepare import split_contigs
split_contigs(Path(sys.argv[1]), Path(sys.argv[2]))' "$D/$DS/contigs.fna.gz" "$W/split.fa" || return 1
  "$sb" -t "$T" -i -r 150 "$W/split.fa" > "$D/logs/split-index.log" 2>&1 || return 1
  mkdir -p "$W/split_depth"
  for s in ${1//,/ }; do
    r=($(reads "$s")) || return 1
    t0=$(date +%s)
    "$sb" -t "$T" --use-index -r 150 -R 6 --aemb "$W/split.fa" "${r[0]}" "${r[1]}" 2> "$D/logs/split-$s.log" \
      | gzip > "$W/split_depth/$s.tsv.gz"
    local rc=("${PIPESTATUS[@]}")
    echo "[$(stamp)] split depth $s: ${rc[*]} after $(( $(date +%s) - t0 )) s"
    [ "${rc[*]}" = "0 0" ] || return 1
    put "$W/split_depth/$s.tsv.gz" "$DSB/split_depth/" || return 1
  done
  echo done > "$W/split_depth/done"; put "$W/split_depth/done" "$DSB/split_depth/" || return 1
  rm -f "$W/split.fa" "$W"/split.fa.*
}

checkm2db() {  # the CheckM2 database on the job disk ($CHECKM2DB), and CheckM2's own test
  local dir="$D/checkm2db" f t0 zurl md5
  pixi install --frozen -e checkm2 > /dev/null || return 1
  mkdir -p "$dir"
  t0=$(date +%s)
  f=$(gcloud storage ls "$B/binner/refs/checkm2/*.dmnd" 2> /dev/null | head -1)
  if [ -n "$f" ]; then
    get "$f" "$dir/" || return 1
  else
    # CheckM2 1.1.0's database (its README: Zenodo record 14897628, version 3). `checkm2
    # database --download` failed to resolve the DOI on this VM (job 20261218t143218z).
    zurl=https://zenodo.org/api/records/14897628/files/checkm2_database.tar.gz/content
    md5=07c10655620843b517d0df0c160d911f
    timeout 30m "$MB/aria2c" -x 4 -s 4 --max-tries=10 --retry-wait=10 --console-log-level=warn \
      --auto-file-renaming=false --allow-overwrite=true -d "$W" -o checkm2_database.tar.gz "$zurl" \
      > "$D/logs/checkm2-db.log" 2>&1 || { tail -n 5 "$D/logs/checkm2-db.log"; return 1; }
    echo "$md5  $W/checkm2_database.tar.gz" | md5sum -c --quiet - || { echo "md5 mismatch: CheckM2 database"; return 1; }
    tar -xzf "$W/checkm2_database.tar.gz" -C "$dir" || return 1
    rm -f "$W/checkm2_database.tar.gz"
    f=$(find "$dir" -name '*.dmnd' | head -1)
    [ -n "$f" ] || { echo "no .dmnd in the CheckM2 archive"; return 1; }
    put "$f" "$B/binner/refs/checkm2/" || return 1
  fi
  CHECKM2DB=$(find "$dir" -name '*.dmnd' | head -1); export CHECKM2DB
  echo "CheckM2 database: $CHECKM2DB, $(du -h "$CHECKM2DB" | cut -f1), md5 $(md5sum "$CHECKM2DB" | cut -c1-32), $(( $(date +%s) - t0 )) s"
  pixi run --frozen -e checkm2 checkm2 --version
  pixi run --frozen -e checkm2 checkm2 testrun --threads "$T" --database_path "$CHECKM2DB" \
    > "$D/logs/checkm2-testrun.log" 2>&1 || { tail -n 20 "$D/logs/checkm2-testrun.log"; return 1; }
  tail -n 6 "$D/logs/checkm2-testrun.log"
}

need_checkm2() {
  [ -n "${CHECKM2DB:-}" ] && [ -s "$CHECKM2DB" ] && return 0
  checkm2db > /dev/null || { echo "no CheckM2 database"; return 1; }
}

refs() {
  [ -s "$D/refs.done" ] && return 0
  get "$B/binner/refs/semibin2-marker.hmm" "$D/" && pixi run binbench refs --from "$D/semibin2-marker.hmm" \
    > /dev/null && touch "$D/refs.done"
}

log_run() {  # label: its last run-log line and run folder -> binner/runs/E070/runs/LABEL/
  local label=$1 dest="$OUT/runs/$1" line="$D/logs/$1.jsonl" run_id
  "$PY" -c '
import json, sys
rows = [json.loads(x) for x in open(sys.argv[1])]
rows = [r for r in rows if r.get("label") == sys.argv[2] and r.get("dataset") == sys.argv[3]]
print(json.dumps(rows[-1], sort_keys=True))' "$RES/runs.jsonl" "$label" "$DS" > "$line" || return 1
  run_id=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$line")
  [ -d "$RUNS/$run_id" ] && { gcloud storage cp -r "$RUNS/$run_id" "$dest/" > /dev/null 2>&1 || return 1; }
  put "$line" "$dest/run.jsonl" || return 1
  "$PY" -c 'import json, sys; r = json.load(open(sys.argv[1])); m = r["metrics"]
print(sys.argv[2], r["run_id"], "NC", m["nc"], "MQ", m["mq"], "Q", m["quality_sum"], "bins", m["bins_scored"])' "$line" "$label"
}

fetch_run() {  # label: a logged run from the bucket into the run log and runs folder
  local label=$1 dest="$OUT/runs/$1" run_id
  exists "$dest/run.jsonl" || return 1
  get "$dest/run.jsonl" "$D/logs/$label.jsonl" || return 1
  run_id=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$label.jsonl")
  [ -d "$RUNS/$run_id" ] || gcloud storage cp -r "$dest/$run_id" "$RUNS/" > /dev/null 2>&1
  grep -q "$run_id" "$RES/runs.jsonl" || cat "$D/logs/$label.jsonl" >> "$RES/runs.jsonl"
  echo "fetched $label ($run_id)"
}

run_v0() {  # config label
  local config=$1 label=$2 before
  if fetch_run "$label"; then return 0; fi
  dataset contigs.fna.gz depth-sam.tsv.gz && refs && need_checkm2 || return 1
  before=$(wc -l < "$RES/runs.jsonl")
  timeout "$(( $(left) - 5 ))m" pixi run binbench run --dataset "$DS" --config "configs/$config.yaml" \
    --label "$label" --threads "$T" > "$D/logs/run-$label.log" 2>&1 || { tail -n 20 "$D/logs/run-$label.log"; return 1; }
  [ "$(wc -l < "$RES/runs.jsonl")" -gt "$before" ] || return 1
  log_run "$label"
}

baseline() {  # tool label
  local tool=$1 label=$2 out="$D/out/$1" kind
  if fetch_run "$label"; then return 0; fi
  dataset contigs.fna.gz depth-sam.tsv.gz && need_checkm2 || return 1
  if [ "$tool" = semibin2 ]; then
    mkdir -p "$D/$DS/split_depth"
    gcloud storage cp "$DSB/split_depth/*.tsv.gz" "$D/$DS/split_depth/" > /dev/null 2>&1 || return 1
  fi
  pixi install --frozen -e "$tool" > /dev/null || return 1
  rm -rf "$out"
  timeout "$(( $(left) - 20 ))m" pixi run binbench baseline --tool "$tool" --dataset "$DS" --out "$out" \
    --threads "$T" > "$D/logs/baseline-$tool.log" 2>&1 || { tail -n 20 "$D/logs/baseline-$tool.log"; return 1; }
  for kind in "" _prerecluster; do
    [ -s "$out/bins$kind.tsv" ] || continue
    pixi run binbench eval --dataset "$DS" --bins "$out/bins$kind.tsv" --tool-meta "$out/baseline.json" \
      --label "$label${kind//_/-}" --threads "$T" > "$D/logs/eval-$label$kind.log" 2>&1 \
      || { tail -n 20 "$D/logs/eval-$label$kind.log"; return 1; }
    log_run "$label${kind//_/-}" || return 1
    put "$out/bins$kind.tsv" "$OUT/runs/$label${kind//_/-}/bins.tsv" || return 1
  done
  put "$out/baseline.json" "$OUT/runs/$label/baseline.json"
}

tsplit() {  # base label, config, label: the product's split on a logged run's bins
  local base=$1 config=$2 label=$3 run_id taxa="$D/$DS/taxonomy/metabuli-gtdb226-taxa.tsv.gz"
  if fetch_run "$label"; then return 0; fi
  fetch_run "$base" > /dev/null || { echo "no logged $base"; return 1; }
  run_id=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$base.jsonl")
  dataset contigs.fna.gz taxonomy/metabuli-gtdb226-taxa.tsv.gz && need_checkm2 || return 1
  "$PY" "$E/tsplit70.py" "$D/$DS/contigs.fna.gz" "$RUNS/$run_id/binner/bins.tsv" "$taxa" "configs/$config.yaml" \
    "$W/$label-bins.tsv" || return 1
  pixi run binbench eval --dataset "$DS" --bins "$W/$label-bins.tsv" --label "$label" --threads "$T" \
    > "$D/logs/eval-$label.log" 2>&1 || { tail -n 20 "$D/logs/eval-$label.log"; return 1; }
  log_run "$label" || return 1
  put "$W/$label-bins.tsv" "$OUT/runs/$label/bins.tsv" && put "$W/$label-bins.tsv.json" "$OUT/runs/$label/split.json"
}

bins_of() {  # label -> the bins.tsv a logged run scored (a binner run's own, or the bucket's)
  local label=$1 run_id
  run_id=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$label.jsonl")
  if [ -s "$RUNS/$run_id/binner/bins.tsv" ]; then echo "$RUNS/$run_id/binner/bins.tsv"; return 0; fi
  get "$OUT/runs/$label/bins.tsv" "$W/$label-bins.tsv" && echo "$W/$label-bins.tsv"
}

species() {  # labels(comma)
  local label arms=() run_id bins
  dataset contigs.fna.gz || return 1
  pixi install --frozen -e checkm2 > /dev/null || return 1
  for label in ${1//,/ }; do
    fetch_run "$label" > /dev/null || { echo "no logged $label"; return 1; }
    run_id=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$label.jsonl")
    bins=$(bins_of "$label") || return 1
    arms+=("$label=$bins=$RUNS/$run_id/metrics.json")
  done
  "$PY" "$E/species70.py" "$D/$DS/contigs.fna.gz" "$PWD/.pixi/envs/checkm2/bin/skani" "$T" "$W/species.json" \
    "${arms[@]}" > "$D/logs/species.log" 2>&1 || { tail -n 20 "$D/logs/species.log"; return 1; }
  tail -n 30 "$D/logs/species.log"
  put "$W/species.json" "$OUT/species.json"
}

miss() {  # labels(comma): the first is the reference
  local label arms=() run_id bins
  dataset contigs.fna.gz || return 1
  for label in ${1//,/ }; do
    fetch_run "$label" > /dev/null || { echo "no logged $label"; return 1; }
    run_id=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$label.jsonl")
    bins=$(bins_of "$label") || return 1
    arms+=("$label=$bins=$RUNS/$run_id/metrics.json")
  done
  "$PY" "$E/miss70.py" "$D/$DS/contigs.fna.gz" "$W/miss.json" "${arms[@]}" > "$D/logs/miss.log" 2>&1 \
    || { tail -n 20 "$D/logs/miss.log"; return 1; }
  cat "$D/logs/miss.log"
  put "$W/miss.json" "$OUT/miss.json"
}

cand() {  # ref label, our label: cand70.py on OUR run's candidate pool against REF's NC bins
  local ref=$1 ours=$2 run_ref run_our bins_ref bins_our
  dataset contigs.fna.gz && need_checkm2 || return 1
  fetch_run "$ref" > /dev/null || { echo "no logged $ref"; return 1; }
  fetch_run "$ours" > /dev/null || { echo "no logged $ours"; return 1; }
  run_ref=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$ref.jsonl")
  run_our=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$ours.jsonl")
  bins_ref=$(bins_of "$ref") && bins_our=$(bins_of "$ours") || return 1
  "$PY" "$E/cand70.py" "$D/$DS/contigs.fna.gz" "$RUNS/$run_our/binner/candidates.npz" "$bins_ref" \
    "$RUNS/$run_ref/metrics.json" "$bins_our" "$RUNS/$run_our/metrics.json" "$T" "$W/cand.json" \
    > "$D/logs/cand.log" 2>&1 || { tail -n 20 "$D/logs/cand.log"; return 1; }
  tail -n 25 "$D/logs/cand.log"
  put "$W/cand.json" "$OUT/cand.json"
}

status=0
for step in "$@"; do
  IFS=: read -r kind a b c <<< "$step"
  echo "[$(stamp)] step $step ($(left) min left)"
  t0=$(date +%s)
  case "$kind" in
    fetch) fetch "$a" "$b" ;;
    asm) asm "$a" ;;
    concat) concat "$a" ;;
    depth) depth "$a" ;;
    split) split_depth "$a" ;;
    checkm2db) checkm2db ;;
    run) run_v0 "$a" "$b" ;;
    baseline) baseline "$a" "$b" ;;
    metabuli) bash experiments/E069-taxonomy-real/vm-e069.sh "$(left)" "metabuli:gtdb226:$DS" ;;
    tsplit) tsplit "$a" "$b" "$c" ;;
    species) species "$a" ;;
    miss) miss "$a" ;;
    cand) cand "$a" "$b" ;;
    *) echo "unknown step $step"; false ;;
  esac
  rc=$?
  echo "[$(stamp)] step $step exit $rc after $(( $(date +%s) - t0 )) s; $(tail -n 1 "$D/logs/memory.log" 2> /dev/null)"
  [ "$rc" -eq 0 ] || status=1
  for f in "$D"/logs/*.log; do put "$f" "$OUT/jobs/$JOB/" > /dev/null 2>&1; done
done
exit $status
