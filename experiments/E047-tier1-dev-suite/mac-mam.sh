#!/usr/bin/env bash
# E047: the tier 1 runs that need no split-contig depth, on the Mac, one at a time.
# For each MAM target: the floor (binbench run), then MetaBAT2 and VAMB
# (binbench baseline, scored with binbench eval --tool-meta). Outputs go to
# scratch/E047/<dataset>/<tool>/; every score lands in results/runs.jsonl.
set -uo pipefail
cd "$(dirname "$0")/../.."
PIXI=${PIXI:-pixi}
THREADS=${THREADS:-4}
for ds in cami2-oral-mam-s6 cami2-gastrointestinal-mam-s0 cami2-skin-mam-s1; do
  echo "== $ds floor $(date -u +%FT%TZ)"
  "$PIXI" run binbench run --dataset "$ds" --config configs/baseline-hdbscan.yaml --label E047-floor
  for tool in metabat2 vamb; do
    out="scratch/E047/$ds/$tool"
    echo "== $ds $tool $(date -u +%FT%TZ)"
    if [ ! -f "$out/baseline.json" ]; then
      "$PIXI" run binbench baseline --tool "$tool" --dataset "$ds" --out "$out" --threads "$THREADS" || continue
    fi
    "$PIXI" run binbench eval --dataset "$ds" --bins "$out/bins.tsv" --tool-meta "$out/baseline.json" \
      --label "E047-$tool"
  done
done
echo "== done $(date -u +%FT%TZ)"
