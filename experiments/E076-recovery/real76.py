"""E076 stage 2 (Mac gate): a truth-free recruiter trained on the cohort's own homology.

Pairs and features are rec76's (`scores-SITE-R-emb.npz`: every unbinned contig of at least
1 kb and its 3 nearest bins by the encoder's embedding). Labels come from no database: xs76's
alignments of unbinned contigs to the other samples' bins that our own 107-marker estimate
rates NC (references chosen per bin by >= 95% identity over >= 30% of the bin):
- positive (i, p): i aligns to p's references at identity >= `POS_IDENT` over >= `POS_COV` of
  its length, and at least as well as to any other bin's references;
- negative (i, p): i aligns to another bin's references at >= `POS_IDENT`, better by at least
  0.01 than to p's;
- unlabelled otherwise (no hit, or p has no references).
A gradient-boosting model on the R-emb features (embedding, neighbours, Leiden stability,
depth, GC, length, marker duplication; not the homology itself) is fitted on the labelled
pairs, out of fold by sample, and predicts every pair, so contigs without any hit are decided
by what the homology taught about the embedding. Arm `+xs` also gives the model the homology
features. Decisions and policies as rec76/pol76 (`all`, `nodup`).

Reported: the pseudo-labels' agreement with Metabuli species (cohort) or truth (oral); NC,
MQ, Q (cohort `checkm2-counts`, all, probe and held out; own-genus share of the added bp) or
truth NC, MQ, Q, purity and bp precision (oral).

With self76's table: `redundant` pairs (the contig covered >= SELF_VETO by the bin's own
contigs, another strain's copy or a repeat); policy `nodup+veto` rejects them, arm
`pseudo+self` gives the model the redundancy as a feature, and `--clean` turns redundant
pseudo-positives into negatives.

Usage: python real76.py SITE [--clean]   (writes real76-SITE[-clean].json)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from rec76 import BASE, DEPTH, MIN_PIECE_BP, THRESHOLDS, apply, decide, fit_predict, taxa  # noqa: E402

POS_IDENT = 0.97
POS_COV = 0.5
SELF_VETO = 0.2  # self76: share of the contig aligned to the bin's own contigs
CLEAN_POS = "--clean" in sys.argv


def main(site: str) -> None:
    run = L.load(site)
    keys = [k for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_PIECE_BP]
    pk = [f"{k[0]}|{k[1]}" for k in keys]
    z = np.load(L.ROOT / "scratch" / "e076" / f"scores-{site}-R-emb.npz")
    i, p = z["i"], z["p"]
    x = np.load(L.ROOT / "scratch" / "e076" / f"xs76-{site}.npz")
    row = {(a, b): r for r, (a, b) in enumerate(zip(x["contig"].tolist(), x["piece"].tolist(), strict=True))}
    rr = np.array([row.get((str(run.ids[a]), pk[b]), -1) for a, b in zip(i, p, strict=True)])
    has = rr >= 0
    xi = np.where(has, x["xs_ident"][np.maximum(rr, 0)], 0.0)
    xc = np.where(has, x["xs_cov"][np.maximum(rr, 0)], 0.0)
    xo = np.where(has, x["xs_other"][np.maximum(rr, 0)], 0.0)
    xn = np.where(has, x["xs_refs"][np.maximum(rr, 0)], 0.0)
    sp_ = L.ROOT / "scratch" / "e076" / f"self76-{site}.npz"
    scov = np.zeros(len(i))
    if sp_.exists():
        s_ = np.load(sp_)
        srow = {(a, b): r for r, (a, b) in enumerate(zip(s_["contig"].tolist(), s_["piece"].tolist(), strict=True))}
        sr = np.array([srow.get((str(run.ids[a]), pk[b]), -1) for a, b in zip(i, p, strict=True)])
        scov = np.where(sr >= 0, s_["self_cov"][np.maximum(sr, 0)], 0.0)
    redundant = scov >= SELF_VETO
    print(f"redundant pairs: {int(redundant.sum())} of {len(i)}", flush=True)
    pos = (xi >= POS_IDENT) & (xc >= POS_COV) & (xi >= xo)
    neg = (xo >= POS_IDENT) & (xo >= xi + 0.01)
    if CLEAN_POS:
        neg = neg | (pos & redundant)
        pos = pos & ~redundant
    lab = pos | neg
    out = {"site": site, "pairs": int(len(i)), "pseudo_pos": int(pos.sum()), "pseudo_neg": int(neg.sum())}
    y_true, known = z["y"], z["known"]
    m = lab & known
    out["pseudo_vs_reference"] = {
        "pos_precision": round(float(y_true[pos & known].mean()), 3),
        "neg_precision": round(float(1 - y_true[neg & known].mean()), 3),
        "coverage_of_true_pos": round(float((pos & known & (y_true == 1)).sum() / max(1, (known & (y_true == 1)).sum())), 3),
        "labelled_known": int(m.sum()),
    }  # fmt: skip
    print(json.dumps(out), flush=True)
    names = list(BASE) + list(DEPTH)
    X0 = np.column_stack([z[f"f_{n}"] for n in names]).astype(np.float32)
    X1 = np.column_stack([X0, scov]).astype(np.float32)
    groups = run.sample[i]
    dup = z["f_sc_dup"]
    if site == "cohort":
        from cm2 import CheckM2
        from reach74 import MODELS, counts, score_pieces

        model = CheckM2(MODELS, threads=4)
        gen = taxa(run, 2)
        gmaj = {}
        for q, k in enumerate(keys):
            v, w = gen[run.pieces[k]], run.lengths[run.pieces[k]]
            if (v >= 0).any():
                gmaj[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
    else:
        from reach74 import truth_eval

        g = run.genome
        main_g = {}
        for q, k in enumerate(keys):
            v, w = g[run.pieces[k]], run.lengths[run.pieces[k]]
            if (v >= 0).any():
                main_g[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
    out["arms"] = {}
    for arm, X in (("pseudo", X0),):
        score = fit_predict(X, pos.astype(int), groups, lab, min(4, len(np.unique(groups))))
        np.save(L.ROOT / "scratch" / "e076" / f"real-{site}-{arm}{'-clean' if CLEAN_POS else ''}.npy", score)
        from gate76 import depth_ok

        dok = depth_ok(run, keys, p, z["f_depth_abs_z"])
        for pol in ("nodup", "nodup+veto", "nodup+veto+depth"):
            keep = dup == 0
            if "veto" in pol:
                keep &= ~redundant
            if "depth" in pol:
                keep &= dok
            for t in THRESHOLDS:
                ai, ap = decide(i[keep], p[keep], score[keep], t)
                pieces = apply(run, keys, ai, ap)
                added = run.lengths[ai].sum()
                if site == "cohort":
                    sc = score_pieces(model, run, pieces)
                    gm = np.array([gmaj.get(q, -2) for q in ap])
                    hg = gen[ai] >= 0
                    own = run.lengths[ai][hg & (gen[ai] == gm)].sum() / max(1, run.lengths[ai][hg].sum())
                    r = {"all": counts(run, sc, pieces), "probe": counts(run, sc, pieces, L.PROBE),
                         "held_out": counts(run, sc, pieces, L.HELD_OUT),
                         "added_mbp": round(added / 1e6, 2), "own_genus_share": round(float(own), 3)}  # fmt: skip
                else:
                    r = truth_eval(run, pieces)
                    ok = run.genome[ai] == np.array([main_g.get(q, -2) for q in ap])
                    r.update({"added_mbp": round(added / 1e6, 2),
                              "precision_bp": round(float(run.lengths[ai][ok].sum() / max(1, added)), 3)})  # fmt: skip
                out["arms"][f"{arm}|{pol}|{t}"] = r
                print(arm, pol, t, json.dumps(r), flush=True)
        L.save_json(out, HERE / f"real76-{site}{'-clean' if CLEAN_POS else ''}.json")


if __name__ == "__main__":
    main(sys.argv[1])
