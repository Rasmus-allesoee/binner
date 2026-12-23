"""E074: what CheckM2's contamination calls are on Oral real, by truth.

Usage: python calls74.py
The default's Oral real pieces of at least 200 kb, by checkm2-counts cell: how many, how many
are NC by truth (completeness > 0.9, purity > 0.95), and medians of truth completeness, purity,
unknown bp share and foreign bp share; and the share of foreign bp from a sibling strain
(a genome of the same OTU_97 group as the main one). Writes calls74-oral.json.
"""

from __future__ import annotations

import json
from collections import defaultdict

import numpy as np

import lib74 as L
from cm2 import CheckM2
from reach74 import MIN_BIN_BP, MODELS, score_pieces

run = L.load("oral")
model = CheckM2(MODELS, threads=4)
pieces = {k: v for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_BIN_BP}
sc = score_pieces(model, run, pieces)
per_bin = {tuple(r["bin"].split("|")): r for r in json.load(open(L.SCRATCH / "oral" / "metrics.json"))["per_bin"]}


def otu(g: int) -> str:
    return run.genome_names[g].rsplit(".", 1)[0]


def cell(c: float, k: float) -> str:
    if c > 90:
        return "NC" if k < 5 else (">90/5-10" if k < 10 else ">90/>=10")
    if c > 70:
        return "70-90/<5" if k < 5 else "70-90/>=5"
    return "other"


groups = defaultdict(list)
for key, idx in pieces.items():
    r = per_bin.get(key)
    g = run.genome[idx]
    known = g >= 0
    if r is None or not known.any():
        continue
    Lb = run.lengths[idx]
    main = np.argmax(np.bincount(g[known], weights=Lb[known]))
    foreign = known & (g != main)
    sib = np.array([otu(x) == otu(main) for x in g[foreign]], dtype=bool)
    groups[cell(*sc[key][:2])].append({
        "tc": r["completeness"], "tp": r["purity"], "unknown": Lb[~known].sum() / Lb.sum(),
        "foreign": Lb[foreign].sum() / Lb.sum(), "sibling_bp": Lb[foreign][sib].sum(),
        "foreign_bp": Lb[foreign].sum()})  # fmt: skip
out = {}
for name, v in groups.items():
    out[name] = {
        "pieces": len(v),
        "truth_nc": sum(x["tc"] > 0.9 and x["tp"] > 0.95 for x in v),
        "median_truth_completeness": float(np.median([x["tc"] for x in v])),
        "median_truth_purity": float(np.median([x["tp"] for x in v])),
        "median_unknown_share": float(np.median([x["unknown"] for x in v])),
        "median_foreign_share": float(np.median([x["foreign"] for x in v])),
        "sibling_share_of_foreign_bp": float(sum(x["sibling_bp"] for x in v) / max(sum(x["foreign_bp"] for x in v), 1)),
    }  # fmt: skip
print(json.dumps(out, indent=1))
L.save_json(out, L.HERE / "calls74-oral.json")
