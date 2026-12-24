"""E075 stage 1: does a new kind of evidence separate the default's look-alike contaminants?

Usage:
  python evid75.py oral     # truth: E074's diag74b with each evidence added; writes evid75-oral.json
  python evid75.py cohort   # no truth: each evidence against Metabuli genus as a proxy label
  python evid75.py oral ARM T ...   # only arm ARM; writes its bins at threshold T as a TSV in
                                    # scratch/e075 for `binbench eval` (run ids)

Evidence per contig of a bin (piece = one bin's contigs in one sample), beside lib74's 15
features:
- G (assembly graph, graph75.py): degree; the bp share of its 1-hop and 2-hop neighbours that
  lie in the piece and in other bins; the share of the piece's bp in its graph component.
- A (amino-acid usage): L1 distance of its 20 amino-acid frequencies (gene calls) from the
  piece's, raw and over the piece's median distance.
- H (protein-hit identity): the median identity of its genes' best hits in CheckM2's UniRef100
  database (a novelty fingerprint), minus the piece's bp-weighted median, raw and absolute;
  the number of hits.
- T (Metabuli genus and species, GTDB R226; the reference point): whether its label is the
  piece's bp majority, and the share of the piece's labelled bp carrying its genus.
Missing values (no edge, no gene, no hit, no label) stay NaN; gradient boosting handles them.

Oral: the same pieces, labels, folds and model as diag74b (flagged = another genome or
unknown), so the base arm reproduces its AUC; arms add one evidence, all but T, and all.
Cohort: in pieces CheckM2 rates > 90% complete (default run), contigs whose genus differs from
the piece's majority against those that match, by the same five-fold model per arm.
"""

from __future__ import annotations

import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import lightgbm as lgb
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402
from cm2 import Annotation, CheckM2  # noqa: E402
from reach74 import MIN_BIN_BP, MODELS, score_pieces, truth_eval  # noqa: E402

SCR = L.ROOT / "scratch" / "e075"
DIAMOND = {"oral": SCR / "cami2-oral-megahit.diamond.tsv.gz",
           "cohort": SCR / "prjna820119-megahit.diamond.tsv.gz"}  # fmt: skip
TAXA = {"cohort": L.ROOT / "scratch/e070/tax/metabuli-gtdb226-taxa.tsv.gz",
        "oral": L.ROOT / "data/cami2-oral-megahit/taxonomy/metabuli-gtdb226-taxa.tsv.gz"}  # fmt: skip
GROUPS = {
    "G": ("g_deg", "g_in1", "g_oth1", "g_in2", "g_oth2", "g_comp", "g_n2"),
    "A": ("a_dist", "a_rel"),
    "H": ("h_dev", "h_abs", "h_hits"),
    "T": ("t_genus", "t_species", "t_gshare"),
}


class Evidence:
    """Per-contig inputs for the new features, aligned to the run's contigs."""

    def __init__(self, run: L.Run, site: str) -> None:
        self.run = run
        g = np.load(SCR / f"graph-{site}.npz")
        names = g["names"]
        self.glen = g["lengths"].astype(np.float64)
        n = len(names)
        e = g["edges"]
        adj = sp.coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n)).tocsr()
        self.adj = ((adj + adj.T) > 0).astype(np.float64).tocsr()
        _, self.comp = connected_components(self.adj, directed=False)
        gpos = {c: i for i, c in enumerate(names)}
        self.gidx = np.array([gpos[c] for c in run.ids])
        # Every binned contig (small ones too) by its piece number; -1 unbinned.
        self.keys = list(run.pieces)
        self._kpos = {k: i for i, k in enumerate(self.keys)}
        self.piece_of = np.full(n, -1)
        for p, k in enumerate(self.keys):
            self.piece_of[self.gidx[run.pieces[k]]] = p
            for c, _ in run.small.get(k, []):
                self.piece_of[gpos[c]] = p
        meta = run.ann.meta
        self.aa = meta[:, :20]
        self.pident, self.hits = self._pident(site)
        self.genus, self.species = self._taxa(site)

    def _pident(self, site: str):
        z = np.load(L.SCRATCH / "annot" / f"{site}.npz")
        pos = {c: i for i, c in enumerate(self.run.ids)}
        to_run = np.array([pos.get(c, -1) for c in z["ids"]])
        vals = defaultdict(list)
        with gzip.open(DIAMOND[site], "rt") as fh:
            for line in fh:
                q, _, pid, _, _ = line.split("\t")
                vals[int(q.split("_", 1)[0])].append(float(pid))
        med = np.full(len(self.run.ids), np.nan)
        hits = np.zeros(len(self.run.ids))
        for i, v in vals.items():
            r = to_run[i]
            if r >= 0:
                med[r] = np.median(v)
                hits[r] = len(v)
        return med, hits

    def _taxa(self, site: str):
        genus = np.full(len(self.run.ids), -1)
        species = np.full(len(self.run.ids), -1)
        gn, sn = {}, {}
        with gzip.open(TAXA[site], "rt") as fh:
            next(fh)
            for line in fh:
                c, _, gg, ss = line.rstrip("\n").split("\t")
                i = self.run.index.get(c)
                if i is None:
                    continue
                if gg:
                    genus[i] = gn.setdefault(gg, len(gn))
                if ss:
                    species[i] = sn.setdefault(ss, len(sn))
        return genus, species

    def features(self, key, idx: np.ndarray) -> np.ndarray:
        """New evidence columns (GROUPS order) for a piece's contigs >= 1 kb."""
        run = self.run
        p = self._kpos[key]
        gi = self.gidx[idx]
        L_ = run.lengths[idx].astype(np.float64)
        rows = self.adj[gi]
        deg = np.asarray(rows.sum(axis=1)).ravel()
        two = ((rows @ self.adj) + rows).tocsr()

        def shares(m: sp.csr_matrix):
            rowid = np.repeat(np.arange(m.shape[0]), np.diff(m.indptr))
            keep = m.indices != gi[rowid]
            cols, rowid = m.indices[keep], rowid[keep]
            pc, bp = self.piece_of[cols], self.glen[cols]
            n = m.shape[0]
            tot = np.bincount(rowid, bp, minlength=n)
            ins = np.bincount(rowid, bp * (pc == p), minlength=n)
            oth = np.bincount(rowid, bp * ((pc >= 0) & (pc != p)), minlength=n)
            cnt = np.bincount(rowid, minlength=n)
            with np.errstate(invalid="ignore", divide="ignore"):
                return ins / tot, oth / tot, cnt

        in1, oth1, _ = shares(rows)
        in2, oth2, n2 = shares(two)
        in1[deg == 0] = oth1[deg == 0] = np.nan
        in2[n2 == 0] = oth2[n2 == 0] = np.nan
        comp = self.comp[gi]
        bp_c = defaultdict(float)
        for c, ln in zip(comp, L_):
            bp_c[c] += ln
        gcomp = np.array([(bp_c[c] - ln) / max(L_.sum() - ln, 1) for c, ln in zip(comp, L_)])
        gcomp[deg == 0] = np.nan
        # amino-acid usage
        aa = self.aa[idx]
        tot = aa.sum(axis=1)
        prof = aa.sum(axis=0) / max(aa.sum(), 1)
        with np.errstate(invalid="ignore", divide="ignore"):
            freq = aa / tot[:, None]
            adist = np.abs(freq - prof).sum(axis=1)
        adist[tot < 50] = np.nan
        med = np.nanmedian(adist) if np.isfinite(adist).any() else np.nan
        arel = adist / med if med and np.isfinite(med) else np.full(len(idx), np.nan)
        # protein-hit identity
        pid = self.pident[idx]
        ok = np.isfinite(pid)
        if ok.any():
            pmed = L._wmedian(pid[ok], L_[ok])
            hdev = pid - pmed
        else:
            hdev = np.full(len(idx), np.nan)
        # taxonomy
        cols_t = []
        for lab in (self.genus[idx], self.species[idx]):
            have = lab >= 0
            same = np.full(len(idx), np.nan)
            if have.any():
                maj = np.argmax(np.bincount(lab[have], weights=L_[have]))
                same[have] = (lab[have] == maj).astype(float)
            cols_t.append(same)
        g = self.genus[idx]
        have = g >= 0
        gshare = np.full(len(idx), np.nan)
        if have.any():
            bpg = defaultdict(float)
            for x, ln in zip(g[have], L_[have]):
                bpg[x] += ln
            totg = sum(bpg.values())
            gshare[have] = [bpg[x] / totg for x in g[have]]
        return np.column_stack([deg, in1, oth1, in2, oth2, gcomp, n2, adist, arel, hdev,
                                np.abs(hdev), self.hits[idx], cols_t[0], cols_t[1], gshare])  # fmt: skip


def oof_auc(X, y, fold_of, extra=None):
    oof = np.zeros(len(y))
    for f in range(5):
        tr, te = fold_of != f, fold_of == f
        m = lgb.LGBMClassifier(n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=40,
                               subsample=0.8, subsample_freq=1, colsample_bytree=0.8, verbose=-1)  # fmt: skip
        m.fit(X[tr], y[tr])
        oof[te] = m.predict_proba(X[te])[:, 1]
    return oof


def arms():
    base = list(range(len(L.FEATURES)))
    off = len(L.FEATURES)
    cols = {}
    for name, f in GROUPS.items():
        cols[name] = list(range(off, off + len(f)))
        off += len(f)
    out = {"base": base}
    for name in GROUPS:
        out[f"+{name}"] = base + cols[name]
    out["+GAH"] = base + cols["G"] + cols["A"] + cols["H"]
    out["+all"] = base + cols["G"] + cols["A"] + cols["H"] + cols["T"]
    return out


def main(site: str, only: str | None = None, export: tuple = ()) -> None:
    run = L.load(site)
    ev = Evidence(run, site)
    model = CheckM2(MODELS, threads=4)
    pieces = {k: v for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_BIN_BP}
    base = score_pieces(model, run, pieces)
    nn = np.load(L.SCRATCH / site / "knn20.npy")
    clean = [v for k, v in pieces.items() if base[k][0] > 90 and base[k][1] < 2]
    sc = L.single_copy_kos(run, clean)
    out = {"site": site, "arms": {}}
    if site == "oral":
        keys = [k for k in pieces if base[k][0] > 50]
        X, y, grp, foreign, used = [], [], [], [], []
        for gi, k in enumerate(keys):
            idx = pieces[k]
            g = run.genome[idx]
            known = g >= 0
            if not known.any():
                continue
            main_g = np.argmax(np.bincount(g[known], weights=run.lengths[idx][known]))
            X.append(np.hstack([L.features(run, idx, nn, sc), ev.features(k, idx)]))
            y.append(g != main_g)
            foreign.append(known & (g != main_g))
            grp.append(np.full(len(idx), gi))
        X, y, grp, foreign = np.vstack(X), np.concatenate(y), np.concatenate(grp), np.concatenate(foreign)
        fold_of = np.random.default_rng(0).integers(0, 5, len(keys))[grp]
        mask = foreign | ~y
        names = list(L.FEATURES) + [c for g in GROUPS.values() for c in g]
        out["coverage"] = {c: float(np.isfinite(X[:, j]).mean()) for j, c in enumerate(names)}
        out["contigs"], out["flagged"], out["foreign"] = int(len(y)), int(y.sum()), int(foreign.sum())
        for arm, cols in arms().items():
            if only is not None and arm != only:
                continue
            oof = oof_auc(X[:, cols], y, fold_of)
            for t in export:
                newp = dict(run.pieces)
                for gi, k in enumerate(keys):
                    sel = grp == gi
                    if sel.any():
                        newp[k] = pieces[k][oof[sel] < float(t)]
                path = SCR / f"oral-evid-{arm.lstrip('+')}-t{t}.bins.tsv"
                with open(path, "w") as fo:
                    fo.write("contig_id\tbin_id\n")
                    for c, b in L.binning(run, newp).items():
                        fo.write(f"{c}\t{b}\n")
                print("wrote", path, flush=True)
            if only is not None:
                return
            res = {"auc_flagged": float(roc_auc_score(y, oof)),
                   "auc_foreign_vs_main": float(roc_auc_score(foreign[mask], oof[mask]))}  # fmt: skip
            sweep = {}
            for t in (0.3, 0.5, 0.7, 0.8, 0.9):
                newp = dict(run.pieces)
                for gi, k in enumerate(keys):
                    sel = grp == gi
                    if sel.any():
                        newp[k] = pieces[k][oof[sel] < t]
                sweep[str(t)] = truth_eval(run, newp)
            res["truth_by_threshold"] = sweep
            out["arms"][arm] = res
            print(arm, json.dumps({k: v for k, v in res.items() if k != "truth_by_threshold"}),
                  {t: (s["nc"], round(s["bp_weighted_purity"], 4)) for t, s in sweep.items()}, flush=True)  # fmt: skip
        out["before"] = truth_eval(run, run.pieces)
    else:
        keys = [k for k in pieces if base[k][0] > 90]
        X, y, grp = [], [], []
        for gi, k in enumerate(keys):
            idx = pieces[k]
            gl = ev.genus[idx]
            have = gl >= 0
            if have.sum() < 2:
                continue
            maj = np.argmax(np.bincount(gl[have], weights=run.lengths[idx][have]))
            f = np.hstack([L.features(run, idx, nn, sc), ev.features(k, idx)])
            X.append(f[have])
            y.append(gl[have] != maj)
            grp.append(np.full(int(have.sum()), gi))
        X, y, grp = np.vstack(X), np.concatenate(y), np.concatenate(grp)
        fold_of = np.random.default_rng(0).integers(0, 5, len(keys))[grp]
        out["contigs"], out["other_genus"] = int(len(y)), int(y.sum())
        for arm, cols in arms().items():
            if arm in ("+T", "+all"):
                continue  # the label is the target here
            oof = oof_auc(X[:, cols], y, fold_of)
            out["arms"][arm] = {"auc_other_genus": float(roc_auc_score(y, oof))}
            print(arm, out["arms"][arm], flush=True)
    L.save_json(out, HERE / f"evid75-{site}.json")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None, tuple(sys.argv[3:]))
