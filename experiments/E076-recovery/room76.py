"""E076: the room for completing the default's bins on the real cohort, with species labels as
the oracle (diagnosis before the bar; no mechanism uses the labels).

Each non-NC piece (bin x sample; CheckM2 by `checkm2-counts`) claims the contigs of at least
1 kb in its sample that carry its bp-majority Metabuli species (GTDB R226) and sit in a given
place; when several pieces of one sample share a majority species, the one with the most bp of
it claims them. Arms by where the claimed contigs come from:
- `unbinned`: unbinned contigs;
- `unbinned+low`: also contigs of pieces CheckM2 rates below MQ (< 50% or >= 10%);
- `any_nonnc`: also contigs of other non-NC pieces;
- `genus_unbinned`: unbinned contigs of the piece's majority genus (a looser label).
Contigs below 1 kb carry no gene annotation, so they are left out (the room is a lower bound).
Reported: NC, MQ, Q (all samples and the five held out) and the bp moved.

Usage: python room76.py   (writes room76-cohort.json)
"""

from __future__ import annotations

import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from cm2 import CheckM2  # noqa: E402
from reach74 import MIN_BIN_BP, MODELS, counts, score_pieces  # noqa: E402


def labels(run, column: int) -> np.ndarray:
    out = np.full(len(run.ids), -1)
    names: dict = {}
    with gzip.open(L.ROOT / "scratch/e070/tax/metabuli-gtdb226-taxa.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            i = run.index.get(f[0])
            if i is not None and f[column]:
                out[i] = names.setdefault(f[column], len(names))
    return out


def main() -> None:
    run = L.load("cohort")
    model = CheckM2(MODELS, threads=4)
    pieces = {k: v for k, v in run.pieces.items()}
    base_sc = score_pieces(model, run, pieces)
    cls = {}
    for k, (c, t, _) in base_sc.items():
        cls[k] = "nc" if (c > 90 and t < 5) else ("mq" if (c > 50 and t < 10) else "low")
    out = {"base": {"all": counts(run, base_sc, pieces), "held_out": counts(run, base_sc, pieces, L.HELD_OUT)}}
    print("base", json.dumps(out["base"]), flush=True)
    owner = np.full(len(run.ids), -1)
    keys = list(pieces)
    for p, k in enumerate(keys):
        owner[pieces[k]] = p
    for arm, col, sources in (("unbinned", 3, {"unbinned"}),
                              ("unbinned+low", 3, {"unbinned", "low"}),
                              ("any_nonnc", 3, {"unbinned", "low", "mq"}),
                              ("genus_unbinned", 2, {"unbinned"})):  # fmt: skip
        lab = labels(run, col)
        # claimant per (sample, label): the non-NC piece with the most bp of that label
        best: dict = {}
        for p, k in enumerate(keys):
            if cls[k] == "nc" or run.lengths[pieces[k]].sum() < MIN_BIN_BP:
                continue
            idx = pieces[k]
            lab_bp = Counter()
            for i in idx:
                if lab[i] >= 0:
                    lab_bp[lab[i]] += run.lengths[i]
            if not lab_bp:
                continue
            major, v = lab_bp.most_common(1)[0]
            key = (run.sample[idx[0]], major)
            if key not in best or v > best[key][1]:
                best[key] = (p, v)
        new = {k: list(v) for k, v in pieces.items()}
        moved = Counter()
        for i in np.flatnonzero(lab >= 0):
            key = (run.sample[i], lab[i])
            if key not in best:
                continue
            p = best[key][0]
            o = owner[i]
            if o == p:
                continue
            src = "unbinned" if o < 0 else cls[keys[o]]
            if src not in sources:
                continue
            new[keys[p]].append(i)
            if o >= 0:
                moved["from_bins"] += run.lengths[i]
            else:
                moved["from_unbinned"] += run.lengths[i]
        # remove moved contigs from their source pieces
        taken = {i for p, k in enumerate(keys) for i in new[k] if owner[i] != p}
        for p, k in enumerate(keys):
            new[k] = np.array([i for i in new[k] if owner[i] == p and i not in taken or owner[i] != p],
                              dtype=np.int64)  # fmt: skip
        sel = {k: v for k, v in new.items() if len(v)}
        sc = score_pieces(model, run, sel)
        res = {"all": counts(run, sc, sel), "held_out": counts(run, sc, sel, L.HELD_OUT),
               "moved_bp": {k: int(v) for k, v in moved.items()}}  # fmt: skip
        out[arm] = res
        print(arm, json.dumps(res), flush=True)
    L.save_json(out, HERE / "room76-cohort.json")


if __name__ == "__main__":
    main()
