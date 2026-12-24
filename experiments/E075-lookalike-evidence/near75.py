"""E075 diagnosis: what keeps Oral real's near-miss genomes from NC under the default (truth).

Usage: python near75.py
For each genome copy (genome, sample) whose genome is NC in no sample, the best bin (most of its
bp) by truth: "dirty" if completeness > 0.9 and purity 0.85-0.95, "incomplete" if completeness
0.75-0.9 and purity >= 0.95. For dirty bins: the non-genome bp split into unknown (chimeric or
ambiguous contigs) and other genomes; for incomplete copies: where the missing bp is (another
bin, unbinned >= 1 kb, unbinned < 1 kb). Writes near75-oral.json.
"""

from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from binbench.metrics import evaluate  # noqa: E402
from binbench.truth import load_truth  # noqa: E402

run = L.load("oral")
truth = load_truth(L.SITES["oral"]["truth"])
binning = L.binning(run, run.pieces)
rep = evaluate(binning, truth, min_bin_bp=200_000, split_separator="C")
nc_genomes = {g["genome"] for g in rep["per_genome"]
              if g["best_bin"] and g["best_completeness"] > 0.9 and g["best_bin_purity"] > 0.95}
bins = {b["bin"]: b for b in rep["per_bin"]}
contig_bin = {}
for c, b in binning.items():
    contig_bin[c] = f"{b}|{c.split('C', 1)[0]}" if "|" not in b else b
# bins are keyed per sample by split_by_sample: label + separator handling
out = {"nc": rep["nc"], "dirty": [], "incomplete": []}
by_key = defaultdict(list)
for c, g in truth.contig_genome.items():
    by_key[(c.split("C", 1)[0], g)].append(c)
for g in rep["per_genome"]:
    if g["genome"] in nc_genomes or not g["best_bin"]:
        continue
    comp, pur = g["best_completeness"], g["best_bin_purity"]
    b = bins[g["best_bin"]]
    if comp > 0.9 and 0.85 <= pur <= 0.95:
        out["dirty"].append({"genome": g["genome"], "sample": g["sample"], "completeness": comp,
                             "purity": pur, "bin_bp": b["bp"], "unknown_bp": b["unknown_bp"],
                             "other_genome_bp": b["bp"] - b["majority_bp"] - b["unknown_bp"]})
    elif 0.75 <= comp <= 0.9 and pur >= 0.95:
        where = defaultdict(int)
        for c in by_key[(g["sample"], g["genome"])]:
            lab = binning.get(c)
            ln = truth.contig_length[c]
            if lab is None:
                where["unbinned_ge1kb" if ln >= 1000 else "unbinned_lt1kb"] += ln
            elif not g["best_bin"].startswith(lab):
                where["other_bin"] += ln
        out["incomplete"].append({"genome": g["genome"], "sample": g["sample"], "completeness": comp,
                                  "purity": pur, "size": g["size"], **where})
for k in ("dirty", "incomplete"):
    print(k, len(out[k]), "distinct genomes", len({x["genome"] for x in out[k]}))
d = out["dirty"]
print("dirty: unknown bp share of non-genome", sum(x["unknown_bp"] for x in d) /
      max(1, sum(x["unknown_bp"] + x["other_genome_bp"] for x in d)))
inc = out["incomplete"]
for key in ("other_bin", "unbinned_ge1kb", "unbinned_lt1kb"):
    print("incomplete missing", key, sum(x.get(key, 0) for x in inc) /
          max(1, sum(x["size"] * (1 - x["completeness"]) for x in inc)))
L.save_json(out, HERE / "near75-oral.json")
