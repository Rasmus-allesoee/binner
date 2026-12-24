"""E076 stage 1: evidence-limited ceilings of recruiters on the default's bins.

For every unbinned contig of at least 1 kb (not in any bin, recruits included), its `K`
nearest bins of its sample by the encoder's embedding (cosine distance to each bin's
bp-weighted centre, averaged over the encoder members) are its candidates. Each pair
(contig, bin) gets features the mechanism would see (`FEATURES`); a gradient-boosting model
fitted on labels predicts whether the contig is the bin's genome, out of fold by sample:
- cohort: target = the contig's Metabuli species equals the bin's bp-majority species
  (labelled contigs only are trained on and scored; every contig is predicted);
- oral: target = the contig's genome (truth) equals the bin's main genome.
A contig joins its best candidate if the predicted probability reaches t. Arms:
- `R-emb`: embedding, neighbours, Leiden stability, depth, GC, length, marker duplication;
- `R-emb-nodepth`: the same without the depth features (what the embedding alone carries);
- `R-xs`: R-emb plus cross-sample homology (xs76.py's table: the contig's best alignment to
  the bin's species references in other samples), if the table exists;
- `oracle-K`: the label decides among the same K candidates (the candidate set's room).
Scored: cohort NC, MQ, Q by `checkm2-counts` (all samples, held out) and the genus label of
the added bp; oral truth NC, MQ, Q, purity.

Usage: python rec76.py cohort|oral [arms...]   (writes rec76-SITE.json)
"""

from __future__ import annotations

import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402

K = 3
THRESHOLDS = (0.5, 0.6, 0.7, 0.8, 0.9)
MIN_PIECE_BP = 100_000
BASE = ("d", "d_rel", "d_minus_best", "second_gap", "rank", "knn_share", "knn_binned",
        "stability", "gc_z", "log_len", "log_piece_bp", "sc_dup", "sc_n")  # fmt: skip
DEPTH = ("depth_corr", "depth_z", "depth_abs_z", "depth_rms")


def wmedian(v, w):
    o = np.argsort(v)
    cw = np.cumsum(w[o])
    return float(v[o][np.searchsorted(cw, cw[-1] / 2)])


def taxa(run, column: int) -> np.ndarray:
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


def build_pairs(run, nn, sc_mask):
    """Candidate pairs and their features."""
    keys = [k for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_PIECE_BP]
    owner = np.full(len(run.ids), -1)
    for p, k in enumerate(keys):
        owner[run.pieces[k]] = p
    binned_any = np.zeros(len(run.ids), dtype=bool)
    for v in run.pieces.values():
        binned_any[v] = True
    width = run.emb.shape[1] // run.members
    cen = np.zeros((len(keys), run.emb.shape[1]), dtype=np.float32)
    med = np.zeros(len(keys))
    prof = np.zeros((len(keys), run.logdepth.shape[1]))
    own_m = np.zeros(len(keys))
    own_s = np.zeros(len(keys))
    gc_m = np.zeros(len(keys))
    gc_s = np.zeros(len(keys))
    stab_lab = np.zeros((run.labels.shape[0], len(keys)), dtype=np.int64)
    sc_tot = []
    pbp = np.zeros(len(keys))
    psample = np.zeros(len(keys), dtype=np.int64)
    for p, k in enumerate(keys):
        idx = run.pieces[k]
        w = run.lengths[idx].astype(float)
        pbp[p] = w.sum()
        w = w / w.sum()
        psample[p] = run.sample[idx[0]]
        dist = np.zeros(len(idx))
        for m in range(run.members):
            b = run.emb[idx, m * width : (m + 1) * width]
            c = (w[:, None] * b).sum(axis=0)
            c /= max(np.linalg.norm(c), 1e-9)
            cen[p, m * width : (m + 1) * width] = c
            dist += 1 - b @ c
        med[p] = wmedian(dist / run.members, w)
        D = run.logdepth[idx]
        prof[p] = [wmedian(D[:, j], w) for j in range(D.shape[1])]
        own = D[np.arange(len(idx)), run.own_col[idx]]
        own_m[p] = wmedian(own, w)
        own_s[p] = wmedian(np.abs(own - own_m[p]), w) + 0.05
        g = run.gc[idx]
        gc_m[p] = wmedian(g, w)
        gc_s[p] = wmedian(np.abs(g - gc_m[p]), w) + 0.005
        for r in range(run.labels.shape[0]):
            u, inv = np.unique(run.labels[r, idx], return_inverse=True)
            stab_lab[r, p] = u[np.argmax(np.bincount(inv, weights=run.lengths[idx]))]
        ko = run.ann.ko[idx][:, sc_mask]
        sc_tot.append(np.asarray((ko > 0).sum(axis=0)).ravel() > 0)
    sc_tot = np.array(sc_tot)
    unb = np.flatnonzero(~binned_any)
    rows = []
    for s in np.unique(run.sample[unb]):
        ci = unb[run.sample[unb] == s]
        ps = np.flatnonzero(psample == s)
        if len(ps) == 0:
            continue
        d = np.zeros((len(ci), len(ps)))
        for m in range(run.members):
            d += 1 - run.emb[ci, m * width : (m + 1) * width] @ cen[ps, m * width : (m + 1) * width].T
        d /= run.members
        order = np.argsort(d, axis=1)[:, :K]
        best = d[np.arange(len(ci)), order[:, 0]]
        second = d[np.arange(len(ci)), order[:, 1]] if len(ps) > 1 else best + 1
        for r in range(order.shape[1]):
            for a, i in enumerate(ci):
                rows.append((i, ps[order[a, r]], d[a, order[a, r]], r, best[a], second[a]))
    rows = np.array(rows)
    i = rows[:, 0].astype(np.int64)
    p = rows[:, 1].astype(np.int64)
    dd, rank, best, second = rows[:, 2], rows[:, 3], rows[:, 4], rows[:, 5]
    knn_share = (owner[nn[i]] == p[:, None]).mean(axis=1)
    knn_binned = binned_any[nn[i]].mean(axis=1)
    stab = (run.labels[:, i] == stab_lab[:, p]).mean(axis=0)
    D = run.logdepth[i]
    dc = D - D.mean(axis=1, keepdims=True)
    pc = prof[p] - prof[p].mean(axis=1, keepdims=True)
    corr = (dc * pc).sum(axis=1) / np.maximum(np.linalg.norm(dc, axis=1) * np.linalg.norm(pc, axis=1), 1e-9)
    own = D[np.arange(len(i)), run.own_col[i]]
    dz = (own - own_m[p]) / own_s[p]
    rms = np.sqrt(((D - prof[p]) ** 2).mean(axis=1))
    gz = np.abs(run.gc[i] - gc_m[p]) / gc_s[p]
    ko = run.ann.ko[i][:, sc_mask]
    ko.data = (ko.data > 0).astype(np.float64)
    n_sc = np.asarray(ko.sum(axis=1)).ravel()
    dup = np.asarray(ko.multiply(sc_tot[p]).sum(axis=1)).ravel()
    feats = {
        "d": dd, "d_rel": dd / np.maximum(med[p], 1e-6), "d_minus_best": dd - best,
        "second_gap": second - best, "rank": rank, "knn_share": knn_share,
        "knn_binned": knn_binned, "stability": stab, "gc_z": gz,
        "log_len": np.log10(run.lengths[i]), "log_piece_bp": np.log10(pbp[p]), "sc_dup": dup,
        "sc_n": n_sc, "depth_corr": corr, "depth_z": dz, "depth_abs_z": np.abs(dz),
        "depth_rms": rms,
    }  # fmt: skip
    return keys, i, p, feats


def fit_predict(X, y, groups, train_mask, folds):
    import lightgbm as lgb

    pred = np.zeros(len(y))
    ug = np.unique(groups)
    fold_of = {g: f % folds for f, g in enumerate(ug)}
    fo = np.array([fold_of[g] for g in groups])
    for f in range(folds):
        tr = train_mask & (fo != f)
        m = lgb.LGBMClassifier(n_estimators=300, learning_rate=0.05, num_leaves=31,
                               min_child_samples=40, subsample=0.8, subsample_freq=1,
                               colsample_bytree=0.8, verbose=-1, n_jobs=4)  # fmt: skip
        m.fit(X[tr], y[tr])
        te = fo == f
        pred[te] = m.predict_proba(X[te])[:, 1]
    return pred


def decide(i, p, score, t):
    """Each contig joins its highest-scoring candidate if the score reaches t."""
    o = np.lexsort((-score, i))
    first = np.ones(len(o), dtype=bool)
    first[1:] = i[o][1:] != i[o][:-1]
    sel = o[first]
    sel = sel[score[sel] >= t]
    return i[sel], p[sel]


def apply(run, keys, add_i, add_p):
    new = {k: list(run.pieces[k]) for k in run.pieces}
    for a, b in zip(add_i.tolist(), add_p.tolist(), strict=True):
        new[keys[b]].append(a)
    return {k: np.array(v, dtype=np.int64) for k, v in new.items()}


def main(site: str, arms: list[str]) -> None:
    run = L.load(site)
    nn_path = L.SCRATCH / site / "knn20.npy"
    nn = np.load(nn_path) if nn_path.exists() else L.knn(run)
    clean = [v for k, v in run.pieces.items() if run.lengths[v].sum() >= 1_000_000]
    sc_mask = L.single_copy_kos(run, clean)
    keys, i, p, feats = build_pairs(run, nn, sc_mask)
    print(f"{site}: {len(np.unique(i))} unbinned contigs, {len(i)} pairs, {len(keys)} bins", flush=True)
    if site == "cohort":
        lab = taxa(run, 3)
        gen = taxa(run, 2)
        major = {}
        for q, k in enumerate(keys):
            v = lab[run.pieces[k]]
            w = run.lengths[run.pieces[k]]
            if (v >= 0).any():
                major[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
        pm = np.array([major.get(q, -2) for q in p])
        known = lab[i] >= 0
        y = known & (lab[i] == pm)
        gmaj = {}
        for q, k in enumerate(keys):
            v = gen[run.pieces[k]]
            w = run.lengths[run.pieces[k]]
            if (v >= 0).any():
                gmaj[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
    else:
        g = run.genome
        main_g = {}
        for q, k in enumerate(keys):
            v = g[run.pieces[k]]
            w = run.lengths[run.pieces[k]]
            if (v >= 0).any():
                main_g[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
        pm = np.array([main_g.get(q, -2) for q in p])
        known = np.ones(len(i), dtype=bool)
        y = (g[i] >= 0) & (g[i] == pm)
    groups = run.sample[i]
    out = {"site": site, "pairs": int(len(i)), "positives": int(y.sum()), "arms": {}}
    if site == "cohort":
        from cm2 import CheckM2
        from reach74 import MODELS, counts, score_pieces

        model = CheckM2(MODELS, threads=4)
        base_sc = score_pieces(model, run, run.pieces)
        out["base"] = {"all": counts(run, base_sc, run.pieces),
                       "held_out": counts(run, base_sc, run.pieces, L.HELD_OUT)}  # fmt: skip
    else:
        from reach74 import truth_eval

        out["base"] = truth_eval(run, run.pieces)
    print("base", json.dumps(out["base"]), flush=True)
    xs_path = L.ROOT / "scratch" / "e076" / f"xs76-{site}.npz"
    for arm in arms:
        if arm == "oracle-K":
            score = y.astype(float)
            ts = (0.5,)
        else:
            names = list(BASE) + ([] if arm == "R-emb-nodepth" else list(DEPTH))
            cols = [feats[n] for n in names]
            if arm == "R-xs":
                if not xs_path.exists():
                    print("R-xs: no xs76 table, skipped", flush=True)
                    continue
                z = np.load(xs_path)
                key = {(a, b): r for r, (a, b) in enumerate(zip(z["contig"].tolist(), z["piece"].tolist(), strict=True))}
                pk = [f"{k[0]}|{k[1]}" for k in keys]
                rows = np.array([key.get((str(run.ids[a]), pk[b]), -1) for a, b in zip(i, p, strict=True)])
                print(f"R-xs: {int((rows >= 0).sum())} of {len(rows)} pairs with homology", flush=True)
                for n in ("xs_ident", "xs_cov", "xs_refs", "xs_other"):
                    v = np.where(rows >= 0, z[n][np.maximum(rows, 0)], 0.0)
                    cols.append(v)
            X = np.column_stack(cols).astype(np.float32)
            folds = min(4, len(np.unique(groups)))
            score = fit_predict(X, y.astype(int), groups, known, folds)
            ts = THRESHOLDS
        np.savez(L.ROOT / "scratch" / "e076" / f"scores-{site}-{arm}.npz", i=i, p=p, score=score,
                 y=y, known=known, **{f"f_{n}": v for n, v in feats.items()})  # fmt: skip
        res = {}
        for t in ts:
            ai, ap = decide(i, p, score, t)
            pieces = apply(run, keys, ai, ap)
            added = run.lengths[ai].sum()
            if site == "cohort":
                sc = score_pieces(model, run, pieces)
                gm = np.array([gmaj.get(q, -2) for q in ap])
                lab_g = gen[ai]
                has = lab_g >= 0
                own = run.lengths[ai][has & (lab_g == gm)].sum() / max(1, run.lengths[ai][has].sum())
                r = {"all": counts(run, sc, pieces), "held_out": counts(run, sc, pieces, L.HELD_OUT),
                     "added_contigs": int(len(ai)), "added_mbp": round(added / 1e6, 2),
                     "own_genus_share": round(float(own), 3)}  # fmt: skip
            else:
                r = truth_eval(run, pieces)
                pos = run.genome[ai] == np.array([main_g.get(q, -2) for q in ap])
                r.update({"added_contigs": int(len(ai)), "added_mbp": round(added / 1e6, 2),
                          "precision_bp": round(float(run.lengths[ai][pos].sum() / max(1, added)), 3)})  # fmt: skip
            res[str(t)] = r
            print(arm, t, json.dumps(r), flush=True)
        out["arms"][arm] = res
        L.save_json(out, HERE / f"rec76-{site}.json")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:] or ["oracle-K", "R-emb", "R-emb-nodepth"])
