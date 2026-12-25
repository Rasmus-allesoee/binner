"""E076 iterations 8-9: T-rec with a split-depth chimera filter, then a neighbourhood-majority gate.

A chimeric contig joins two genomes, so its two halves' read counts disagree beyond Poisson
noise in samples where the genomes' abundances differ. Per contig and sample j: counts
c = half depth x half length / 150, Anscombe A(c) = 2 sqrt(c + 3/8), and
D = mean over samples with c1 + c2 >= 4 of (A(c1) - A(c2))^2 / 2 (about 1 if unbroken).
Flag: D above the 99th percentile of D among the run's binned contigs (per run, no labels).
Contigs without an informative sample pass. The flag removes T-rec candidates only.

Arms: T-rec rank0 (nodup) + veto + depth gate (iteration 6's best), with and without the
filter; also rank0 alone with the filter. Iteration 9 adds the majority gate (the bin holds at
least half of the candidate's binned 20 nearest neighbours) and, not eligible, kNN share >= 0.2. Scored as trec76 (cohort `checkm2-counts`; Oral
real truth), plus on Oral real: the flag's AUC for chimeric against correctly added contigs
among T-rec's candidates and among all binned contigs, and the bp each arm adds by kind.

Usage: python chim76.py SITE   (writes chim76-SITE.json)
"""

from __future__ import annotations

import glob
import gzip
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from gate76 import depth_ok  # noqa: E402
from rec76 import MIN_PIECE_BP, apply  # noqa: E402
from trec76 import labels  # noqa: E402

HALVES = {"cohort": L.ROOT / "scratch/e076/halves-cohort.tsv.gz",
          "oral": L.ROOT / "data/cami2-oral-megahit/halves.tsv.gz"}  # fmt: skip
MARKERS = {"cohort": L.ROOT / "scratch/e076/cache/markers-779dd9b95537b252018130c0.tsv",
           "oral": L.ROOT / "scratch/e076/cache/markers-c050ef5e4b267945ca0d4739.tsv"}  # fmt: skip
READ = 150.0
PCT = 99.0


def split_stat(run, site):
    """D per contig of the run (nan where no sample has c1 + c2 >= 4)."""
    out = np.full(len(run.ids), np.nan)
    with gzip.open(HALVES[site], "rt") as fh:
        head = next(fh).rstrip("\n").split("\t")
        ncol = len(head) - 1
        assert ncol % 2 == 0 and all(h.endswith(("_h1", "_h2")) for h in head[1:])
        for line in fh:
            f = line.split("\t", 1)
            i = run.index.get(f[0])
            if i is None:
                continue
            v = np.array(f[1].split("\t"), dtype=np.float64).reshape(-1, 2)
            c = v * (run.lengths[i] / 2.0) / READ
            ok = c.sum(axis=1) >= 4
            if ok.any():
                a = 2.0 * np.sqrt(c[ok] + 0.375)
                out[i] = float(((a[:, 0] - a[:, 1]) ** 2 / 2.0).mean())
    return out


def auc(pos, neg):
    pos, neg = pos[~np.isnan(pos)], neg[~np.isnan(neg)]
    if len(pos) == 0 or len(neg) == 0:
        return None
    allv = np.concatenate([pos, neg])
    r = np.argsort(np.argsort(allv)) + 1.0
    return round(float((r[: len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))), 3)


def oral_status(run):
    st = np.full(len(run.ids), "", dtype=object)
    for f in glob.glob(str(L.ROOT / "scratch/e067/oral-labels/*.labels.tsv.gz")):
        with gzip.open(f, "rt") as fh:
            h = next(fh).rstrip("\n").split("\t")
            k = h.index("status")
            for line in fh:
                r = line.rstrip("\n").split("\t")
                i = run.index.get(r[0])
                if i is not None:
                    st[i] = r[k]
    return st


def main(site: str) -> None:
    run = L.load(site)
    keys = [k for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_PIECE_BP]
    sp_ = labels(run, site, 3)
    gen = labels(run, site, 2)
    z = np.load(L.ROOT / "scratch" / "e076" / f"scores-{site}-R-emb.npz")
    i, p, rank, dup = z["i"], z["p"], z["f_rank"], z["f_sc_dup"]
    maj, gmaj = {}, {}
    for q, k in enumerate(keys):
        idx = run.pieces[k]
        for lab, d in ((sp_, maj), (gen, gmaj)):
            v, w = lab[idx], run.lengths[idx]
            if (v >= 0).any():
                d[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
    binned = np.zeros(len(run.ids), dtype=bool)
    for v in run.pieces.values():
        binned[v] = True

    D = split_stat(run, site)
    thr = float(np.nanpercentile(D[binned], PCT))
    flag = np.nan_to_num(D, nan=0.0) > thr
    out = {"threshold": round(thr, 3), "informative_share": round(float((~np.isnan(D)).mean()), 3),
           "flagged_share_unbinned": round(float(flag[~binned].mean()), 4),
           "flagged_share_binned": round(float(flag[binned].mean()), 4)}  # fmt: skip
    print("stat", json.dumps(out), flush=True)

    if site == "cohort":
        from cm2 import CheckM2
        from reach74 import MODELS, counts, score_pieces

        cm = CheckM2(MODELS, threads=4)
        base = score_pieces(cm, run, run.pieces)
        out["base"] = {"all": counts(run, base, run.pieces), "held_out": counts(run, base, run.pieces, L.HELD_OUT)}
    else:
        from reach74 import truth_eval

        out["base"] = truth_eval(run, run.pieces)
        g = run.genome
        main_g = {}
        for q, k in enumerate(keys):
            v, w = g[run.pieces[k]], run.lengths[run.pieces[k]]
            if (v >= 0).any():
                main_g[q] = np.bincount(v[v >= 0], weights=w[v >= 0]).argmax()
        st = oral_status(run)
        lab_ok = (st == "labelled") & binned
        out["auc_binned_chimeric_vs_labelled"] = auc(D[(st == "chimeric") & binned], D[lab_ok])
    print("base", json.dumps(out["base"]), flush=True)

    pk = [f"{k[0]}|{k[1]}" for k in keys]
    s_ = np.load(L.ROOT / "scratch" / "e076" / f"self76-{site}.npz")
    srow = {(a, b): r for r, (a, b) in enumerate(zip(s_["contig"].tolist(), s_["piece"].tolist(), strict=True))}
    sr = np.array([srow.get((str(run.ids[a]), pk[b]), -1) for a, b in zip(i, p, strict=True)])
    redundant = np.where(sr >= 0, s_["self_cov"][np.maximum(sr, 0)], 0.0) >= 0.2
    dok = depth_ok(run, keys, p, z["f_depth_abs_z"])
    t_rec = (rank == 0) & (dup == 0) & (sp_[i] >= 0) & (sp_[i] == np.array([maj.get(q, -2) for q in p]))

    if site == "oral":
        cand = t_rec & ~redundant & dok
        ci, cp = i[cand], p[cand]
        right = run.genome[ci] == np.array([main_g.get(q, -2) for q in cp])
        out["auc_candidates_chimeric_vs_right"] = auc(D[ci][st[ci] == "chimeric"], D[ci][right])

    # our 107 markers (the product's nodup): a candidate may not carry a family its bin holds
    fam = {}
    rows_c, rows_f = [], []
    with open(MARKERS[site]) as fh:
        next(fh)
        next(fh)
        for line in fh:
            c, f = line.rstrip("\n").split("\t")
            a = run.index.get(c)
            if a is not None:
                rows_c.append(a)
                rows_f.append(fam.setdefault(f, len(fam)))
    from scipy.sparse import csr_matrix

    mk = csr_matrix((np.ones(len(rows_c)), (rows_c, rows_f)), shape=(len(run.ids), len(fam)))
    mk.data[:] = 1.0
    held = np.array([np.asarray(mk[run.pieces[k]].sum(axis=0)).ravel() > 0 for k in keys])
    mdup = np.asarray(mk[i].multiply(held[p]).sum(axis=1)).ravel() > 0
    t_rec_m = (rank == 0) & ~mdup & (sp_[i] >= 0) & (sp_[i] == np.array([maj.get(q, -2) for q in p]))
    ks, kb = z["f_knn_share"], z["f_knn_binned"]
    majority = np.where(kb > 0, ks / np.maximum(kb, 1e-9), 0.0) >= 0.5
    base9 = t_rec & ~redundant & dok
    for variant, m in (("rank0+veto+depth", base9),
                       ("rank0+veto+depth+chim", base9 & ~flag[i]),
                       ("rank0+chim", t_rec & ~flag[i]),
                       ("rank0+veto+depth+majority", base9 & majority),
                       ("rank0+veto+depth+knn0.2 (not eligible)", base9 & (ks >= 0.2)),
                       ("rank0+depth+majority (no veto)", t_rec & dok & majority),
                       ("markers: rank0+depth+majority (product)", t_rec_m & dok & majority),
                       ("markers: rank0+veto+depth+majority", t_rec_m & ~redundant & dok & majority)):  # fmt: skip
        ai, ap = i[m], p[m]
        pieces = apply(run, keys, ai, ap)
        added = run.lengths[ai].sum()
        if site == "cohort":
            sc = score_pieces(cm, run, pieces)
            gm = np.array([gmaj.get(q, -2) for q in ap])
            hg = gen[ai] >= 0
            own = run.lengths[ai][hg & (gen[ai] == gm)].sum() / max(1, run.lengths[ai][hg].sum())
            r = {"all": counts(run, sc, pieces), "held_out": counts(run, sc, pieces, L.HELD_OUT),
                 "added_mbp": round(added / 1e6, 2), "own_genus_share": round(float(own), 3)}  # fmt: skip
        else:
            r = truth_eval(run, pieces)
            ok = run.genome[ai] == np.array([main_g.get(q, -2) for q in ap])
            kinds = {"right": run.lengths[ai][ok].sum()}
            for s in ("chimeric", "ambiguous", "unaligned"):
                kinds[s] = run.lengths[ai][(st[ai] == s) & ~ok].sum()
            kinds["other genome"] = added - sum(kinds.values())
            r.update({"added_mbp": round(added / 1e6, 2),
                      "precision_bp": round(float(kinds["right"] / max(1, added)), 3),
                      "kinds_mbp": {a: round(b / 1e6, 3) for a, b in kinds.items()}})  # fmt: skip
        out[variant] = r
        print(variant, json.dumps(r), flush=True)
    L.save_json(out, HERE / f"chim76-{site}.json")


if __name__ == "__main__":
    main(sys.argv[1])
