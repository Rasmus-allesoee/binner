"""E076: recruitment policies on top of rec76's pair scores (truth-free rules only).

A policy decides, from rec76's out-of-fold scores, which unbinned contig joins which bin:
- `all`: the best candidate if its score reaches t (rec76's own decision);
- `protect`: never add to a bin that our own 107-marker estimate (selection.tsv) rates
  complete (> 90% and < 5%): those are already NC by our own measure;
- `nodup`: reject a contig carrying a single-copy KO the bin already holds;
- `protect+nodup`: both.
Reported: NC, MQ, Q by `checkm2-counts` (cohort, all and held out) or truth (oral), the
own-genus share of added bp (cohort) or bp precision (oral), and how many of the base's NC
bins are lost and non-NC bins gained.

Usage: python pol76.py SITE ARM   (needs scratch/e076/scores-SITE-ARM.npz from rec76.py)
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from rec76 import MIN_PIECE_BP, THRESHOLDS, apply, decide, taxa  # noqa: E402


def main(site: str, arm: str) -> None:
    run = L.load(site)
    keys = [k for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_PIECE_BP]
    z = np.load(L.ROOT / "scratch" / "e076" / f"scores-{site}-{arm}.npz")
    i, p, score, dup = z["i"], z["p"], z["score"], z["f_sc_dup"]
    ours = {}
    with open(L.SCRATCH / site / "selection.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ours[row["bin_id"]] = (float(row["completeness"]), float(row["contamination"]))
    ours_nc = np.array([ours.get(k[0], (0, 100))[0] > 90 and ours.get(k[0], (0, 100))[1] < 5 for k in keys])
    if site == "cohort":
        from cm2 import CheckM2
        from reach74 import MODELS, counts, score_pieces

        model = CheckM2(MODELS, threads=4)
        base = score_pieces(model, run, run.pieces)
        gen = taxa(run, 2)
        gmaj = {}
        for q, k in enumerate(keys):
            v, w = gen[run.pieces[k]], run.lengths[run.pieces[k]]
            if (v >= 0).any():
                gmaj[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
        base_nc = {k for k, (c, t, _) in base.items() if c > 90 and t < 5}
    else:
        from reach74 import truth_eval

        g = run.genome
        main_g = {}
        for q, k in enumerate(keys):
            v, w = g[run.pieces[k]], run.lengths[run.pieces[k]]
            if (v >= 0).any():
                main_g[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
    out = {}
    for pol in ("all", "protect", "nodup", "protect+nodup"):
        keep = np.ones(len(i), dtype=bool)
        if "protect" in pol:
            keep &= ~ours_nc[p]
        if "nodup" in pol:
            keep &= dup == 0
        for t in THRESHOLDS:
            ai, ap = decide(i[keep], p[keep], score[keep], t)
            pieces = apply(run, keys, ai, ap)
            added = run.lengths[ai].sum()
            if site == "cohort":
                sc = score_pieces(model, run, pieces)
                now_nc = {k for k, (c, tt, _) in sc.items() if c > 90 and tt < 5}
                gm = np.array([gmaj.get(q, -2) for q in ap])
                has = gen[ai] >= 0
                own = run.lengths[ai][has & (gen[ai] == gm)].sum() / max(1, run.lengths[ai][has].sum())
                r = {"all": counts(run, sc, pieces), "held_out": counts(run, sc, pieces, L.HELD_OUT),
                     "nc_lost": len(base_nc - now_nc), "nc_gained": len(now_nc - base_nc),
                     "added_mbp": round(added / 1e6, 2), "own_genus_share": round(float(own), 3)}  # fmt: skip
            else:
                r = truth_eval(run, pieces)
                pos = run.genome[ai] == np.array([main_g.get(q, -2) for q in ap])
                r.update({"added_mbp": round(added / 1e6, 2),
                          "precision_bp": round(float(run.lengths[ai][pos].sum() / max(1, added)), 3)})  # fmt: skip
            out[f"{pol}@{t}"] = r
            print(pol, t, json.dumps(r), flush=True)
    L.save_json(out, HERE / f"pol76-{site}-{arm}.json")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
