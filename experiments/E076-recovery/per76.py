"""E076 iteration 2: a recruiter trained on the bins' own hidden periphery (truth-free).

Homology labels (real76) are species-level, and on Oral real, where sister strains co-occur,
they taught the recruiter to add the wrong strain. Here the labels come from the bins
themselves, which are strain-level clusters:
- *hidden periphery:* in each bin of at least 100 kb, the members farthest from its centre
  (the outer `HIDE_SHARE` of its contigs by embedding distance) are hidden, i.e. treated as
  unbinned, and the bin's centre, depth profile, neighbourhood and Leiden label are recomputed
  without them; their pairs with their 3 nearest bins are labelled 1 for their own bin, 0
  otherwise;
- *genomes without a bin:* a random `NONE_SHARE` of the bins is hidden whole; its members'
  pairs are all 0.
Two rounds with different random choices give the training pairs. The model and features are
rec76's R-emb (embedding distance, neighbours, Leiden stability, depth, GC, length, marker
duplication). The threshold is set truth-free: the smallest t at which hidden whole bins' bp
accepted into another bin is at most `ALPHA` of their bp (the false-accept rate, as E063's
calibration). Real unbinned contigs are then decided by the model trained on all rounds.

Reported as real76 (cohort `checkm2-counts`, own-genus share; oral truth) for the calibrated
t and a sweep.

Usage: python per76.py SITE   (writes per76-SITE.json)
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from rec76 import BASE, DEPTH, MIN_PIECE_BP, THRESHOLDS, apply, build_pairs, decide, taxa  # noqa: E402

HIDE_SHARE = 0.2
NONE_SHARE = 0.15
ROUNDS = 2
ALPHA = 0.02
NAMES = list(BASE) + list(DEPTH)


def hidden_rounds(run, nn, sc_mask, seed):
    """Training pairs from hidden periphery and hidden whole bins."""
    rng = np.random.default_rng(seed)
    keys = [k for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_PIECE_BP]
    width = run.emb.shape[1] // run.members
    new = dict(run.pieces)
    hid_owner = {}
    none = set()
    for k in keys:
        idx = run.pieces[k]
        if rng.random() < NONE_SHARE:
            del new[k]
            none.add(k)
            for c in idx:
                hid_owner[c] = None
            continue
        w = run.lengths[idx].astype(float)
        w /= w.sum()
        d = np.zeros(len(idx))
        for m in range(run.members):
            b = run.emb[idx, m * width : (m + 1) * width]
            c = (w[:, None] * b).sum(axis=0)
            c /= max(np.linalg.norm(c), 1e-9)
            d += 1 - b @ c
        n_hide = int(round(HIDE_SHARE * len(idx)))
        if n_hide == 0 or len(idx) - n_hide < 3:
            continue
        far = idx[np.argsort(-d)[:n_hide]]
        new[k] = np.setdiff1d(idx, far)
        for c in far:
            hid_owner[c] = k
    sub = replace(run, pieces=new)
    k2, i, p, feats = build_pairs(sub, nn, sc_mask)
    hidden = np.array([c in hid_owner for c in i])
    y = np.array([hid_owner.get(c) == k2[q] if c in hid_owner else False for c, q in zip(i, p, strict=True)])
    is_none = np.array([c in hid_owner and hid_owner[c] is None for c in i])
    X = np.column_stack([feats[n] for n in NAMES]).astype(np.float32)
    return X[hidden], y[hidden].astype(int), i[hidden], is_none[hidden], run.sample[i[hidden]]


def main(site: str) -> None:
    import lightgbm as lgb

    run = L.load(site)
    nn = np.load(L.SCRATCH / site / "knn20.npy")
    clean = [v for k, v in run.pieces.items() if run.lengths[v].sum() >= 1_000_000]
    sc_mask = L.single_copy_kos(run, clean)
    Xs, ys, ii, nones, gs = [], [], [], [], []
    for r in range(ROUNDS):
        X, y, i, nn_, g = hidden_rounds(run, nn, sc_mask, seed=r)
        Xs.append(X), ys.append(y), ii.append(i), nones.append(nn_), gs.append(g)
        print(f"round {r}: {len(y)} hidden pairs, {int(y.sum())} positive, {int(nn_.sum())} from hidden bins", flush=True)
    X, y, i_h, none, g = (np.concatenate(a) for a in (Xs, ys, ii, nones, gs))
    params = dict(n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=40,
                  subsample=0.8, subsample_freq=1, colsample_bytree=0.8, verbose=-1, n_jobs=4)  # fmt: skip
    # calibration: out-of-fold scores of hidden pairs, by sample
    ug = np.unique(g)
    fo = np.array([dict(zip(ug, np.arange(len(ug)) % 4, strict=True))[s] for s in g])
    oof = np.zeros(len(y))
    for f in range(4):
        m = lgb.LGBMClassifier(**params).fit(X[fo != f], y[fo != f])
        oof[fo == f] = m.predict_proba(X[fo == f])[:, 1]
    ln = run.lengths[i_h].astype(float)
    cal = {}
    for t in np.arange(0.3, 0.99, 0.02):
        # each hidden contig's best pair; false accept: from a hidden whole bin, accepted anywhere
        o = np.lexsort((-oof, i_h))
        first = np.ones(len(o), dtype=bool)
        first[1:] = i_h[o][1:] != i_h[o][:-1]
        b = o[first]
        acc = oof[b] >= t
        fa = (ln[b] * (acc & none[b])).sum() / max(1, (ln[b] * none[b]).sum())
        tp = (ln[b] * (acc & (y[b] == 1))).sum() / max(1, (ln[b] * (~none[b])).sum())
        cal[round(float(t), 2)] = (round(float(fa), 4), round(float(tp), 4))
    t_cal = min((t for t, (fa, _) in cal.items() if fa <= ALPHA), default=0.98)
    print("calibration (t: false-accept, recall of hidden periphery):", {t: cal[t] for t in list(cal)[::5]}, flush=True)
    print(f"calibrated t = {t_cal}", flush=True)
    model = lgb.LGBMClassifier(**params).fit(X, y)
    z = np.load(L.ROOT / "scratch" / "e076" / f"scores-{site}-R-emb.npz")
    keys = [k for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_PIECE_BP]
    Xr = np.column_stack([z[f"f_{n}"] for n in NAMES]).astype(np.float32)
    score = model.predict_proba(Xr)[:, 1]
    np.save(L.ROOT / "scratch" / "e076" / f"per-{site}.npy", score)
    i, p, dup = z["i"], z["p"], z["f_sc_dup"]
    out = {"site": site, "t_calibrated": t_cal, "calibration": {str(k): v for k, v in cal.items()}, "arms": {}}
    if site == "cohort":
        from cm2 import CheckM2
        from reach74 import MODELS, counts, score_pieces

        cm = CheckM2(MODELS, threads=4)
        gen = taxa(run, 2)
        gmaj = {}
        for q, k in enumerate(keys):
            v, w = gen[run.pieces[k]], run.lengths[run.pieces[k]]
            if (v >= 0).any():
                gmaj[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
    else:
        from reach74 import truth_eval

        gg = run.genome
        main_g = {}
        for q, k in enumerate(keys):
            v, w = gg[run.pieces[k]], run.lengths[run.pieces[k]]
            if (v >= 0).any():
                main_g[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
    keep = dup == 0
    for t in sorted(set(THRESHOLDS) | {t_cal}):
        ai, ap = decide(i[keep], p[keep], score[keep], t)
        pieces = apply(run, keys, ai, ap)
        added = run.lengths[ai].sum()
        if site == "cohort":
            sc = score_pieces(cm, run, pieces)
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
        out["arms"][f"nodup|{t}"] = r
        print(("CAL " if t == t_cal else "") + f"nodup {t}", json.dumps(r), flush=True)
    L.save_json(out, HERE / f"per76-{site}.json")


if __name__ == "__main__":
    main(sys.argv[1])
