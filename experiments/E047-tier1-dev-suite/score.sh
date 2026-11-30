#!/usr/bin/env bash
# E047: score job C's outputs on the Mac. Every folder in binner/baselines/
# stamped after $SINCE is fetched to scratch/E047/<dataset>/<tool>/ and scored
# with binbench eval (both universes; one line each in results/runs.jsonl).
# A folder is scored once; run it again as outputs arrive.
# Folder names are <dataset>-<tool>[-nobams|-jgi]-<UTC time>. Labels:
# E047-<tool>, with SemiBin2 from split depth on Oral as E047-semibin2-splitdepth
# and SemiBin2's bins before reclustering as <label>-prerecluster.
set -uo pipefail
cd "$(dirname "$0")/../.."
PIXI=${PIXI:-pixi}
B=${BINNER_BUCKET:-gs://dl-binner-archive-167650584170}
SINCE=${SINCE:-20261130T034539Z}
# Longest first, so cami2-oral does not swallow cami2-oral-mam-s6.
DATASETS="cami2-gastrointestinal-mam-s0 cami2-oral-mam-s6 cami2-skin-mam-s1
cami2-gastrointestinal cami2-skin cami2-oral"
for url in $(gcloud storage ls "$B/binner/baselines/"); do
  name=$(basename "$url")
  stamp=${name##*-}
  [[ "$stamp" =~ ^[0-9]{8}T[0-9]{6}Z$ && "$stamp" > "$SINCE" ]] || continue
  ds=""
  for d in $DATASETS; do [[ "$name" == "$d-"* ]] && { ds=$d; break; }; done
  [ -n "$ds" ] || { echo "skip $name: unknown dataset"; continue; }
  tool=${name#"$ds-"}; tool=${tool%"-$stamp"}
  case "$tool" in semibin2-nobams) label=E047-semibin2-splitdepth ;; *) label=E047-$tool ;; esac
  out="scratch/E047/$ds/$tool"
  [ -f "$out/.scored" ] && continue  # scored by an earlier call
  mkdir -p "$out"
  gcloud storage cp -q "${url}*" "$out/" || { echo "fetch $name failed"; continue; }
  meta=(); [ -f "$out/baseline.json" ] && meta=(--tool-meta "$out/baseline.json")
  echo "== $ds $tool ($name)"
  "$PIXI" run binbench eval --dataset "$ds" --bins "$out/bins.tsv" ${meta[@]+"${meta[@]}"} --label "$label"
  if [ -s "$out/bins_prerecluster.tsv" ]; then
    "$PIXI" run binbench eval --dataset "$ds" --bins "$out/bins_prerecluster.tsv" ${meta[@]+"${meta[@]}"} \
      --label "$label-prerecluster"
  fi
  touch "$out/.scored"
done
