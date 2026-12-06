#!/usr/bin/env bash
# E058: per-assembly EM depth (asm-em) for every sample of one site, from E057's saved
# equivalence classes. One sample at a time: asm-em uses all cores.
#
# Usage: bash depths.sh CONTIGS CARD_DEPTH CLASSES_DIR OUT_DIR [ASM-EM OPTIONS...]
#   CONTIGS      the site's contigs (the reference the classes index), e.g. data/<site>/contigs.fna.gz
#   CARD_DEPTH   the card's depth table; its header gives the samples
#   CLASSES_DIR  holds <sample>.classes.tsv.gz (binner/runs/E057/<site>/aemb/ in the bucket)
#   OUT_DIR      gets <sample>.tsv (contig, plain, asm-split, asm-em) and <sample>.log
# ASM_EM names the binary (default: scratch/E058/target/release/asm-em, built from asm-em/
# with `cargo build --release`). Then run tables.py on OUT_DIR.
set -euo pipefail
contigs=$1 card=$2 classes=$3 out=$4
shift 4
ASM_EM="${ASM_EM:-scratch/E058/target/release/asm-em}"
mkdir -p "$out"
for s in $(head -1 "$card" | cut -f2-); do
  if [ -s "$out/$s.tsv" ] && [ -s "$out/$s.log" ]; then
    echo "$s: done before"
    continue
  fi
  "$ASM_EM" "$contigs" "$classes/$s.classes.tsv.gz" "$@" > "$out/$s.tsv.part" 2> "$out/$s.log"
  mv "$out/$s.tsv.part" "$out/$s.tsv"
  echo "$s: $(cat "$out/$s.log")"
done
