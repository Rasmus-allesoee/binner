"""E074 stage 1 (Mac, offline): scorers of foreign contigs and removal policies.

Usage:
  python clean74.py SITE START [SEED]

SITE is cohort or oral; START is `base` (the run's own pieces) or `selection` (after
reach74.py's selection). Steps:
1. Pieces of at least 200 kb scored by `checkm2-counts` (cm2.py).
2. Single-copy KOs from the clean NC pieces (completeness > 90, contamination < 2).
3. Synthetic contamination (truth-free): each clean NC piece of at least 500 kb is a host; its
   three nearest fine clusters (the pool's highest Leiden resolution, same sample, no contig in
   common, at least 100 kb) are donors; one bag per donor holds the host and donor contigs
   adding up to 3-30% of the host's bp, the donor's contigs nearest the host first in half the
   bags and in random order in the others. Injected contigs are positives.
4. S-learn: LightGBM on lib74's features, trained on 80% of the hosts; AUC on the other 20%;
   a second round drops host contigs the first model scores above 0.5 (likely real
   contamination). S-heur: the mean within-piece rank of embedding distance, 1 - neighbour
   share, 1 - stability, depth deviation, GC deviation and duplicated single-copy KOs.
5. On Oral real, both scorers' AUC against truth in mixed pieces (the main genome's copy over
   90% complete, purity under 0.95), foreign = a known genome other than the main one.
6. Policies on pieces with checkm2-counts completeness > 50: P-check (remove the top-m contigs,
   m chosen by completeness - 5 x contamination, at least 1 point better, at most 30% of the bp)
   and P-thr (remove contigs scored at or above the threshold giving 90% precision on the
   synthetic validation bags), for both scorers.
7. Counts before and after by checkm2-counts (cohort: all samples and the held-out five), and
   by truth on Oral real.

Outputs clean74-SITE-START.json beside this file and the cleaned pieces per policy in
scratch/e074/SITE/.
"""

from __future__ import annotations

import json
import sys
import time

import lightgbm as lgb
import numpy as np
from sklearn.metrics import roc_auc_score

import lib74 as L
from cm2 import CheckM2
from reach74 import MIN_BIN_BP, MODELS, counts, score_pieces, truth_eval

HEUR = ("emb_rel", "knn_share", "stability", "depth_abs_z", "gc_z", "ko_dup_frac")
SIGN = {"knn_share": -1, "stability": -1}


def heur_score(feat: np.ndarray) -> np.ndarray:
    cols = [L.FEATURES.index(f) for f in HEUR]
    ranks = []
    for c, name in zip(cols, HEUR, strict=True):
        v = feat[:, c] * SIGN.get(name, 1)
        ranks.append(np.argsort(np.argsort(v)) / max(len(v) - 1, 1))
    return np.mean(ranks, axis=0)


def centre(run, idx):
    w = run.lengths[idx].astype(np.float64)
    c = (w[:, None] * run.emb[idx]).sum(axis=0)
    return c / max(np.linalg.norm(c), 1e-9)


def synthetic(run, hosts, nn, sc, rng):
    fine = np.flatnonzero(run.labels_res == run.labels_res.max())[0]
    lab = run.labels[fine]
    X, y, group, bags, noise = [], [], [], [], []
    for h, (key, idx) in enumerate(hosts):
        s = run.sample[idx[0]]
        hbp = run.lengths[idx].sum()
        in_host = np.zeros(len(run.ids), dtype=bool)
        in_host[idx] = True
        same = np.flatnonzero((run.sample == s) & ~in_host)
        cl = lab[same]
        u, inv = np.unique(cl, return_inverse=True)
        bpc = np.bincount(inv, weights=run.lengths[same])
        touched = np.unique(lab[idx])
        ok = np.flatnonzero((bpc >= 100_000) & ~np.isin(u, touched))
        if len(ok) == 0:
            continue
        hc = centre(run, idx)
        cents = np.array([centre(run, same[inv == j]) for j in ok])
        near = ok[np.argsort(-(cents @ hc))[:3]]
        for j in near:
            donor = same[inv == j]
            f = rng.uniform(0.03, 0.30)
            if rng.random() < 0.5:
                order = donor[np.argsort(-(run.emb[donor] @ hc))]
            else:
                order = rng.permutation(donor)
            cum = np.cumsum(run.lengths[order])
            take = order[: max(1, int(np.searchsorted(cum, f * hbp)) + 1)]
            bag = np.concatenate([idx, take])
            X.append(L.features(run, bag, nn, sc))
            y.append(np.r_[np.zeros(len(idx)), np.ones(len(take))])
            group.append(np.full(len(bag), h))
            bags.append(np.full(len(bag), len(bags)))
            if run.genome is not None:
                g = run.genome[idx]
                known = g >= 0
                main = np.argmax(np.bincount(g[known], weights=run.lengths[idx][known]))
                tg = run.genome[take]
                noise.append(run.lengths[take][tg == main].sum() / run.lengths[take].sum())
    return np.vstack(X), np.concatenate(y), np.concatenate(group), np.concatenate(bags), noise


def fit(X, y, seed):
    m = lgb.LGBMClassifier(n_estimators=300, learning_rate=0.05, num_leaves=31,
                           min_child_samples=40, subsample=0.8, subsample_freq=1,
                           colsample_bytree=0.8, random_state=seed, verbose=-1)  # fmt: skip
    m.fit(X, y)
    return m


def policies(run, model_cm2, pieces, base, scorer, thr):
    """P-check and P-thr: {name: new pieces}."""
    out = {"check": dict(pieces), "thr": dict(pieces)}
    for key, idx in pieces.items():
        comp0, cont0, _ = base[key]
        if comp0 <= 50 or run.lengths[idx].sum() < MIN_BIN_BP:
            continue
        s = scorer(key, idx)
        order = np.argsort(-s)
        cum = np.cumsum(run.lengths[idx][order])
        limit = int(np.searchsorted(cum, 0.30 * cum[-1]))
        ms = sorted(set(list(range(1, min(limit, 40) + 1)) + list(np.unique(np.geomspace(41, max(limit, 41), 10).astype(int)))))
        ms = [m for m in ms if 1 <= m <= limit]
        if ms:
            subsets = [np.sort(idx[order[m:]]) for m in ms]
            comp, cont, _ = model_cm2.score(L.membership_of(run, subsets), run.ann)
            q = comp - 5 * cont
            j = int(np.argmax(q))
            if q[j] >= comp0 - 5 * cont0 + 1:
                out["check"][key] = subsets[j]
        keep = idx[s < thr]
        if len(keep) < len(idx):
            out["thr"][key] = keep
    return out


def main(site: str, start: str, seed: int = 0) -> None:
    t0 = time.time()
    rng = np.random.default_rng(seed)
    run = L.load(site)
    run.labels_res = np.load(L.SCRATCH / site / "candidates.npz")["runs"][:, 2]
    cache = L.SCRATCH / site / "knn20.npy"
    if cache.exists():
        nn = np.load(cache)
    else:
        nn = L.knn(run)
        np.save(cache, nn)
    model = CheckM2(MODELS, threads=4)
    pieces = {k: v for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_BIN_BP}
    if start == "selection":
        sel = np.load(L.SCRATCH / site / "selection74.npy", allow_pickle=True)
        pieces.update({tuple(k): v for k, v in sel})
    base = score_pieces(model, run, pieces)
    clean = [v for k, v in pieces.items() if base[k][0] > 90 and base[k][1] < 2]
    sc = L.single_copy_kos(run, clean)
    hosts = [(k, v) for k, v in pieces.items()
             if base[k][0] > 90 and base[k][1] < 2 and run.lengths[v].sum() >= 500_000]  # fmt: skip
    X, y, group, bag, noise = synthetic(run, hosts, nn, sc, rng)
    hold = rng.random(len(hosts)) < 0.2
    tr, va = ~hold[group], hold[group]
    m1 = fit(X[tr], y[tr], seed)
    p_tr = m1.predict_proba(X[tr])[:, 1]
    keep = ~((y[tr] == 0) & (p_tr > 0.5))
    m2 = fit(X[tr][keep], y[tr][keep], seed)
    pv = m2.predict_proba(X[va])[:, 1]
    auc_syn = {"learn_r1": float(roc_auc_score(y[va], m1.predict_proba(X[va])[:, 1])),
               "learn_r2": float(roc_auc_score(y[va], pv))}  # fmt: skip
    hv = np.concatenate([heur_score(X[va][bag[va] == b]) for b in np.unique(bag[va])])
    yv = np.concatenate([y[va][bag[va] == b] for b in np.unique(bag[va])])
    auc_syn["heur"] = float(roc_auc_score(yv, hv))
    order = np.argsort(-pv)
    prec = np.cumsum(y[va][order]) / np.arange(1, len(order) + 1)
    ok = np.flatnonzero(prec >= 0.9)
    thr = float(pv[order][ok[-1]]) if len(ok) else 1.0
    out = {"site": site, "start": start, "seed": seed, "pieces": len(pieces),
           "hosts": len(hosts), "bags_rows": int(len(y)), "positives": int(y.sum()),
           "single_copy_kos": int(sc.sum()), "auc_synthetic": auc_syn, "thr_p90": thr,
           "removed_host_rows_r2": int((~keep).sum()),
           "importance": dict(zip(L.FEATURES, m2.booster_.feature_importance("gain").round(1).tolist(), strict=True))}  # fmt: skip
    if noise:
        out["synthetic_label_noise_bp_share_median"] = float(np.median(noise))
        out["synthetic_label_noise_bp_share_mean"] = float(np.mean(noise))
    feats = {k: L.features(run, v, nn, sc) for k, v in pieces.items() if base[k][0] > 50}
    learn = {k: m2.predict_proba(f)[:, 1] for k, f in feats.items()}
    heur = {k: heur_score(f) for k, f in feats.items()}
    if run.genome is not None:  # truth only scores
        per_bin = {tuple(r["bin"].split("|")): r for r in json.load(open(L.SCRATCH / site / "metrics.json"))["per_bin"]}
        ys, sl, sh = [], [], []
        for k in feats:
            r = per_bin.get(k)
            if r is None or r["completeness"] <= 0.9 or r["purity"] >= 0.95 or k not in run.pieces or pieces[k] is not run.pieces[k]:
                continue
            idx = pieces[k]
            g = run.genome[idx]
            known = g >= 0
            main = np.argmax(np.bincount(g[known], weights=run.lengths[idx][known]))
            ys.append((g != main)[known])
            sl.append(learn[k][known])
            sh.append(heur[k][known])
        ys, sl, sh = map(np.concatenate, (ys, sl, sh))
        out["truth_mixed_pieces_contigs"] = int(len(ys))
        out["truth_foreign_contigs"] = int(ys.sum())
        out["auc_truth"] = {"learn": float(roc_auc_score(ys, sl)), "heur": float(roc_auc_score(ys, sh))}
    res = {}
    for name, scores in (("learn", learn), ("heur", heur)):
        thr_s = thr if name == "learn" else 2.0  # the heuristic has no calibrated threshold
        pol = policies(run, model, pieces, base, lambda k, i, s=scores: s[k], thr_s)  # noqa: B023
        for pname, newp in pol.items():
            if name == "heur" and pname == "thr":
                continue
            changed = [k for k in newp if newp[k] is not pieces[k]]
            sc_new = dict(base)
            if changed:
                sc_new.update(score_pieces(model, run, {k: newp[k] for k in changed}))
            entry = {"changed": len(changed),
                     "removed_bp": int(sum(run.lengths[pieces[k]].sum() - run.lengths[newp[k]].sum() for k in changed)),
                     "after": counts(run, sc_new, newp)}  # fmt: skip
            if site == "cohort":
                entry["held_out_after"] = counts(run, sc_new, newp, L.HELD_OUT)
                entry["probe_after"] = counts(run, sc_new, newp, L.PROBE)
            else:
                merged = dict(run.pieces)
                merged.update(newp)
                entry["truth_after"] = truth_eval(run, merged)
            res[f"{name}-{pname}"] = entry
            np.save(L.SCRATCH / site / f"clean74-{start}-{name}-{pname}.npy",
                    np.array([(k, newp[k]) for k in newp], dtype=object), allow_pickle=True)  # fmt: skip
    out["before"] = counts(run, base, pieces)
    if site == "cohort":
        out["held_out_before"] = counts(run, base, pieces, L.HELD_OUT)
        out["probe_before"] = counts(run, base, pieces, L.PROBE)
    else:
        merged = dict(run.pieces)
        merged.update(pieces)
        out["truth_before"] = truth_eval(run, merged)
    out["policies"] = res
    out["seconds"] = round(time.time() - t0)
    print(json.dumps(out, indent=1))
    L.save_json(out, L.HERE / f"clean74-{site}-{start}.json")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 0)
