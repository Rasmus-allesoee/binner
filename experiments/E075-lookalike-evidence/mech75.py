"""E075 stage 1: graph mechanisms simulated on the default's bins.

Usage:
  python mech75.py oral     # truth NC, MQ, Q, purity; writes mech75-oral.json
  python mech75.py cohort   # checkm2-counts and the genus check of moved bp; mech75-cohort.json
  python mech75.py oral export   # also writes each arm's bins (scratch/e075) for `binbench eval`

Mechanisms on each sample's k141 graph (graph75.py), applied to the default's bins (pieces):
- complete-1: an unbinned contig (any length) joins a piece if its binned graph neighbours all
  lie in that piece; repeated until nothing changes (label propagation, as GraphBin).
- complete-1d: complete-1, and the contig's own-sample depth is within a factor of 2 of the
  piece's bp-weighted median (GraphBin2 also asks for similar coverage).
- clean-1: a piece's contig (>= 1 kb) with binned graph neighbours, none of them in its own
  piece, leaves the piece.
- clean+complete: clean-1, then complete-1d.
Reported per mechanism: bp moved, and on Oral real the share of moved bp that belongs to the
piece's main genome by truth (precision); NC, MQ, Q and purity after it.
"""

from __future__ import annotations

import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from binner.io import read_depth  # noqa: E402

SCR = L.ROOT / "scratch" / "e075"


def load_graph(site: str):
    g = np.load(SCR / f"graph-{site}.npz")
    names = [str(x) for x in g["names"]]
    n = len(names)
    e = g["edges"]
    adj = sp.coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n)).tocsr()
    adj = ((adj + adj.T) > 0).tocsr()
    return names, g["lengths"], adj


def own_depth(site: str, names: list[str]) -> np.ndarray:
    dt = read_depth(L.SITES[site]["depth"])
    plain = [j for j, s in enumerate(dt.samples) if not s.endswith("_asm_em")]
    col = {dt.samples[j]: j for j in plain}
    pos = {c: i for i, c in enumerate(dt.contigs)}
    out = np.full(len(names), np.nan)
    for i, c in enumerate(names):
        r = pos.get(c)
        if r is not None:
            out[i] = dt.values[r, col[c.split("C", 1)[0]]]
    return out


def initial(run: L.Run, names: list[str]):
    """Piece number of every graph contig (-1 unbinned), and the piece keys."""
    gpos = {c: i for i, c in enumerate(names)}
    keys = list(run.pieces)
    piece = np.full(len(names), -1)
    for p, k in enumerate(keys):
        for i in run.pieces[k]:
            piece[gpos[str(run.ids[i])]] = p
        for c, _ in run.small.get(k, []):
            piece[gpos[c]] = p
    return piece, keys


def complete(piece, adj, lengths, depth=None, factor=2.0):
    piece = piece.copy()
    keys = np.unique(piece[piece >= 0])
    med = {}
    if depth is not None:
        for p in keys:
            m = piece == p
            d, w = depth[m], lengths[m].astype(float)
            ok = np.isfinite(d)
            med[p] = L._wmedian(d[ok], w[ok]) if ok.any() else np.nan
    while True:
        changed = 0
        un = np.flatnonzero(piece < 0)
        rows = adj[un]
        new = piece.copy()
        for r, u in enumerate(un):
            nb = rows.indices[rows.indptr[r] : rows.indptr[r + 1]]
            labs = piece[nb]
            labs = labs[labs >= 0]
            if len(labs) == 0 or (labs != labs[0]).any():
                continue
            p = labs[0]
            if depth is not None:
                if not np.isfinite(depth[u]) or not np.isfinite(med[p]):
                    continue
                ratio = (depth[u] + 0.1) / (med[p] + 0.1)
                if ratio > factor or ratio < 1 / factor:
                    continue
            new[u] = p
            changed += 1
        piece = new
        if not changed:
            return piece


def clean(piece, adj, lengths, min_len=1000):
    out = piece.copy()
    for u in np.flatnonzero((piece >= 0) & (lengths >= min_len)):
        nb = adj.indices[adj.indptr[u] : adj.indptr[u + 1]]
        labs = piece[nb]
        labs = labs[labs >= 0]
        if len(labs) and (labs != piece[u]).all():
            out[u] = -1
    return out


def binning_of(piece, names, keys):
    return {names[i]: f"{keys[p][0]}|{keys[p][1]}" for i, p in enumerate(piece) if p >= 0}


def main(site: str, export: bool = False) -> None:
    run = L.load(site)
    names, lengths, adj = load_graph(site)
    piece0, keys = initial(run, names)
    depth = own_depth(site, names)
    deg = np.asarray(adj.sum(axis=1)).ravel()
    big = lengths >= 1000
    out = {"site": site, "joins": int(adj.nnz // 2),
           "contigs_ge1kb_with_join": float((deg[big] > 0).mean()),
           "binned_bp_with_join": float(lengths[(piece0 >= 0) & (deg > 0)].sum() / lengths[piece0 >= 0].sum()),
           "mechanisms": {}}  # fmt: skip
    arms = {"before": piece0, "complete-1": complete(piece0, adj, lengths),
            "complete-1d": complete(piece0, adj, lengths, depth)}
    arms["clean-1"] = clean(piece0, adj, lengths)
    arms["clean+complete"] = complete(arms["clean-1"], adj, lengths, depth)
    if export:
        for arm, pc in arms.items():
            path = SCR / f"{site}-mech-{arm}.bins.tsv"
            with open(path, "w") as fo:
                fo.write("contig_id\tbin_id\n")
                for c, b in binning_of(pc, names, keys).items():
                    fo.write(f"{c}\t{b}\n")
            print("wrote", path, flush=True)
        return
    if site == "oral":
        from binbench.metrics import evaluate, summary
        from binbench.truth import load_truth

        truth = load_truth(L.SITES["oral"]["truth"])
        gen = np.array([truth.contig_genome[c] for c in names])
        for arm, pc in arms.items():
            rep = evaluate(binning_of(pc, names, keys), truth, min_bin_bp=200_000, split_separator="C")
            s = summary(rep)
            res = {k: s[k] for k in ("nc", "mq", "quality_sum", "bp_weighted_purity", "assigned_fraction")}
            added = (pc >= 0) & (piece0 < 0)
            removed = (pc < 0) & (piece0 >= 0)
            main = {}
            for p in range(len(keys)):
                m = piece0 == p
                if m.any():
                    g, w = np.unique(gen[m], return_inverse=True)
                    main[p] = g[np.argmax(np.bincount(w, weights=lengths[m]))]
            ok_add = sum(lengths[i] for i in np.flatnonzero(added) if gen[i] == main.get(pc[i]))
            ok_rem = sum(lengths[i] for i in np.flatnonzero(removed) if gen[i] != main.get(piece0[i]))
            res.update({"added_bp": int(lengths[added].sum()), "added_main_share":
                        ok_add / max(1, lengths[added].sum()), "removed_bp": int(lengths[removed].sum()),
                        "removed_not_main_share": ok_rem / max(1, lengths[removed].sum())})  # fmt: skip
            out["mechanisms"][arm] = res
            print(arm, json.dumps(res), flush=True)
    else:
        from cm2 import CheckM2
        from reach74 import MIN_BIN_BP, MODELS, counts, score_pieces

        model = CheckM2(MODELS, threads=4)
        genus = {}
        with gzip.open(L.ROOT / "scratch/e070/tax/metabuli-gtdb226-taxa.tsv.gz", "rt") as fh:
            next(fh)
            for line in fh:
                c, _, gg, _ = line.rstrip("\n").split("\t")
                if gg:
                    genus[c] = gg
        gs = defaultdict(lambda: defaultdict(float))
        for j in np.flatnonzero(piece0 >= 0):
            g = genus.get(names[j])
            if g:
                gs[piece0[j]][g] += lengths[j]
        maj_genus = {p: max(d, key=d.get) for p, d in gs.items()}
        for arm, pc in arms.items():
            pieces = {}
            for p, k in enumerate(keys):
                mem = np.flatnonzero(pc == p)
                big_idx = [run.index[names[i]] for i in mem if names[i] in run.index]
                pieces[k] = np.array(big_idx, dtype=np.int64)
            sel = {k: v for k, v in pieces.items() if run.lengths[v].sum() >= MIN_BIN_BP}
            sc = score_pieces(model, run, sel)
            res = counts(run, sc, sel)
            res_h = counts(run, sc, sel, samples=L.HELD_OUT)
            moved = defaultdict(float)
            for i in np.flatnonzero(pc != piece0):
                p = pc[i] if pc[i] >= 0 else piece0[i]
                g = genus.get(names[i])
                cls = "none" if g is None else ("own" if g == maj_genus.get(p) else "other")
                moved[("add_" if pc[i] >= 0 else "rem_") + cls] += lengths[i]
            out["mechanisms"][arm] = {"all": res, "held_out": res_h, "moved_bp_by_genus": dict(moved)}
            print(arm, json.dumps(out["mechanisms"][arm]), flush=True)
    L.save_json(out, HERE / f"mech75-{site}.json")


if __name__ == "__main__":
    main(sys.argv[1], len(sys.argv) > 2 and sys.argv[2] == "export")
