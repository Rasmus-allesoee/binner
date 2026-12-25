"""E076: does the product's label recruiter (binner.taxrecruit) reproduce iteration 9's arm?

Runs `binner.taxrecruit.recruit_by_label` on the default's bins with the same inputs as
chim76.py's arm `markers: rank0+veto+depth+majority` (the encoder's embedding, Metabuli's
species, our 107 markers, own-sample depth, minimap2 for the veto) and scores the result as
chim76 does: cohort `checkm2-counts` (all, held out), Oral real truth.

Usage: python prod76.py SITE   (writes prod76-SITE.json)
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from chim76 import MARKERS  # noqa: E402
from rec76 import apply  # noqa: E402
from trec76 import TAXA  # noqa: E402

from binner.taxonomy import read_taxa  # noqa: E402
from binner.taxrecruit import recruit_by_label  # noqa: E402


def main(site: str) -> None:
    run = L.load(site)
    ids = [str(c) for c in run.ids]
    binning = {}
    for (b, _s), v in run.pieces.items():
        for a in v:
            binning[ids[a]] = b
    species = read_taxa(TAXA[site], ids, "species")
    fam, rc, rf = {}, [], []
    with open(MARKERS[site]) as fh:
        next(fh)
        next(fh)
        for line in fh:
            c, f = line.rstrip("\n").split("\t")
            a = run.index.get(c)
            if a is not None:
                rc.append(a)
                rf.append(fam.setdefault(f, len(fam)))
    counts = csr_matrix((np.ones(len(rc)), (rc, rf)), shape=(len(ids), len(fam)))
    own = run.logdepth[np.arange(len(ids)), run.own_col]
    t0 = time.time()
    _, stats, added = recruit_by_label(
        binning, ids, run.lengths, run.sample, run.emb, run.members, species, counts, own,
        L.SITES[site]["contigs"], threads=6,
    )  # fmt: skip
    stats["seconds"] = round(time.time() - t0, 1)
    print("stats", json.dumps(stats), flush=True)
    key_of = {}
    for k in run.pieces:
        key_of.setdefault(k[0], []).append(k)
    keys = list(run.pieces)
    kidx = {k: q for q, k in enumerate(keys)}
    ai = np.array([run.index[c] for c, _ in added], dtype=np.int64)
    ap = np.array([kidx[(b, run.sample_names[run.sample[run.index[c]]])] for c, b in added],
                  dtype=np.int64)  # fmt: skip
    pieces = apply(run, keys, ai, ap)
    out = {"stats": stats, "added_mbp": round(run.lengths[ai].sum() / 1e6, 2)}
    if site == "cohort":
        from cm2 import CheckM2
        from reach74 import MODELS, counts as cnt, score_pieces

        cm = CheckM2(MODELS, threads=4)
        sc = score_pieces(cm, run, pieces)
        out.update(all=cnt(run, sc, pieces), held_out=cnt(run, sc, pieces, L.HELD_OUT))
    else:
        from reach74 import truth_eval

        out.update(truth_eval(run, pieces))
    print(site, json.dumps(out), flush=True)
    L.save_json(out, HERE / f"prod76-{site}.json")


if __name__ == "__main__":
    main(sys.argv[1])
