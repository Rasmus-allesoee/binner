"""E074 stage 1: a run's contigs, bins, embedding, depth, gene content and truth, aligned, and
the per-contig features a cleaner scores.

`load(name)` returns a `Run` for `cohort` (prjna820119-megahit, the default's run
20261222T225534Z-be5ab7) or `oral` (cami2-oral-megahit, run 20261223T025721Z-3f1f0c), from the
files in scratch/e074/<name>/ and the dataset's contigs and depth. Arrays are over the run's
contigs of at least 1 kb in its own order (candidates.npz); binned contigs below 1 kb (recruits
from 500 bp) are kept per piece in `small`, so a binning can be rebuilt whole for scoring.

A *piece* is one bin's contigs in one sample: CheckM2 and truth both score bins per sample.

`features(run, piece, knn, single_copy)` describes each contig of a piece relative to the piece
(the cleaner's inputs; `FEATURES` names the columns):
- embedding: cosine distance to the piece's bp-weighted centre (mean over encoder members),
  that distance over the piece's median, and its rank in the piece;
- neighbours: the share of the contig's 20 nearest same-sample contigs (embedding) in the piece;
- stability: the share of the pool's Leiden runs that put the contig in the cluster holding
  most of the piece's bp (foreign contigs join only at coarse resolutions);
- depth: correlation of log depth across samples with the piece's median profile, and the
  own-sample log depth's deviation from the piece's median in units of its spread;
- GC: deviation from the piece's median in units of its spread;
- gene content: single-copy KOs on the contig that also sit on another contig of the piece,
  that count over the contig's single-copy KOs, and their number;
- size: log10 length, share of the piece's bp, log10 piece bp.
Truth (`genome`) is used only to score; no feature reads it.
"""

from __future__ import annotations

import csv
import gzip
import json
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRATCH = ROOT / "scratch" / "e074"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "src"))

from cm2 import Annotation  # noqa: E402

from binner.io import read_depth  # noqa: E402

SITES = {
    "cohort": {
        "contigs": ROOT / "scratch/e070/contigs.fna.gz",
        "depth": ROOT / "scratch/e070/depth-sam.tsv.gz",
        "truth": None,
        "run": "20261222T225534Z-be5ab7",
    },
    "oral": {
        "contigs": ROOT / "data/cami2-oral-megahit/contigs.fna.gz",
        "depth": ROOT / "data/cami2-oral-megahit/depth-sam.tsv.gz",
        "truth": ROOT / "data/cami2-oral-megahit/truth.tsv",
        "run": "20261223T025721Z-3f1f0c",
    },
}
HELD_OUT = ("D25", "D3", "D30", "D7", "D9")
PROBE = ("D10", "D20", "D24")
FEATURES = (
    "emb_dist", "emb_rel", "emb_rank", "knn_share", "stability", "depth_corr", "depth_z",
    "depth_abs_z", "gc_z", "ko_dup", "ko_dup_frac", "ko_sc", "log_len", "bp_share", "log_piece_bp",
)  # fmt: skip


def sample_of(contig: str) -> str:
    return contig.split("C", 1)[0]


@dataclass
class Run:
    name: str
    ids: np.ndarray
    index: dict
    lengths: np.ndarray
    sample: np.ndarray
    sample_names: list
    labels: np.ndarray
    emb: np.ndarray
    members: int
    logdepth: np.ndarray
    own_col: np.ndarray
    gc: np.ndarray
    ann: Annotation
    pieces: dict  # (bin, sample) -> contig indices (>= 1 kb)
    small: dict  # (bin, sample) -> [(contig id, length)] below 1 kb
    small_ann: dict  # contig id -> None (no annotation below 1 kb)
    genome: np.ndarray | None
    genome_names: list | None


def _gc(path: Path, wanted: dict) -> np.ndarray:
    out = np.zeros(len(wanted))
    name, gc, at = None, 0, 0

    def flush():
        if name in wanted:
            out[wanted[name]] = gc / max(1, gc + at)

    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                name, gc, at = line[1:].split()[0], 0, 0
            else:
                s = line.strip().upper()
                g = s.count("G") + s.count("C")
                gc += g
                at += s.count("A") + s.count("T")
    flush()
    return out


def load(name: str) -> Run:
    site = SITES[name]
    d = SCRATCH / name
    cand = np.load(d / "candidates.npz")
    ids = cand["ids"]
    index = {c: i for i, c in enumerate(ids)}
    lengths = cand["lengths"]
    sample_names = [str(s) for s in cand["sample_names"]]
    sample = cand["samples"]
    emb_z = np.load(d / "emb.npz")
    assert np.array_equal(emb_z["ids"], ids), "embedding and pool list different contigs"
    members = int(emb_z["members"])
    x = emb_z["x"].astype(np.float32)
    width = x.shape[1] // members
    blocks = [x[:, k * width : (k + 1) * width] for k in range(members)]
    blocks = [b / np.maximum(np.linalg.norm(b, axis=1, keepdims=True), 1e-9) for b in blocks]
    emb = np.hstack(blocks)
    cache = d / "aligned.npz"
    if cache.exists():
        z = np.load(cache)
        logdepth, own_col, gc = z["logdepth"], z["own_col"], z["gc"]
    else:
        dt = read_depth(site["depth"])
        plain = [j for j, s in enumerate(dt.samples) if not s.endswith("_asm_em")]
        pos = {c: i for i, c in enumerate(dt.contigs)}
        rows = np.array([pos[c] for c in ids])
        logdepth = np.log1p(dt.values[rows][:, plain]).astype(np.float32)
        names = [dt.samples[j] for j in plain]
        own_col = np.array([names.index(sample_names[s]) for s in sample])
        gc = _gc(site["contigs"], index)
        np.savez(cache, logdepth=logdepth, own_col=own_col, gc=gc)
    ann = None
    if (SCRATCH / "annot" / f"{name}.npz").exists():
        ann_full = Annotation.load(SCRATCH / "annot" / f"{name}.npz")
        pos = {c: i for i, c in enumerate(ann_full.ids)}
        rows = np.array([pos.get(c, -1) for c in ids])
        assert (rows >= 0).all(), "contigs of the run without annotation"
        ann = Annotation(ids, lengths, ann_full.meta[rows], ann_full.ko[rows])
    pieces: dict = defaultdict(list)
    small: dict = defaultdict(list)
    small_len = {}
    with open(d / "bins.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            c, b = row["contig_id"], row["bin_id"]
            i = index.get(c)
            key = (b, sample_of(c))
            if i is None:
                small[key].append(c)
                small_len[c] = None
            else:
                pieces[key].append(i)
    pieces = {k: np.array(v) for k, v in pieces.items()}
    genome = genome_names = None
    if site["truth"] is not None:
        gnames: dict = {}
        genome = np.full(len(ids), -1)
        tl = {}
        with open(site["truth"]) as fh:
            next(fh)
            for line in fh:
                c, g, length = line.rstrip("\n").split("\t")
                if c in small_len:
                    tl[c] = int(length)
                i = index.get(c)
                if i is not None and g:
                    genome[i] = gnames.setdefault(g, len(gnames))
        genome_names = list(gnames)
        small_len.update(tl)
    small = {k: [(c, small_len.get(c)) for c in v] for k, v in small.items()}
    return Run(name, ids, index, lengths, sample, sample_names, cand["labels"], emb, members,
               logdepth, own_col, gc, ann, pieces, small, small_len, genome, genome_names)  # fmt: skip


def knn(run: Run, k: int = 20, chunk: int = 4096) -> np.ndarray:
    """Each contig's k nearest same-sample contigs by embedding (cosine over members)."""
    out = np.zeros((len(run.ids), k), dtype=np.int64)
    for s in range(len(run.sample_names)):
        idx = np.flatnonzero(run.sample == s)
        x = run.emb[idx]
        for a in range(0, len(idx), chunk):
            sim = x[a : a + chunk] @ x.T
            rows = np.arange(sim.shape[0])
            sim[rows, a + rows] = -np.inf
            part = np.argpartition(-sim, k, axis=1)[:, :k]
            out[idx[a : a + chunk]] = idx[part]
    return out


def single_copy_kos(run: Run, clean_pieces: list[np.ndarray], present=0.3, once=0.9):
    """KOs present in at least `present` of the clean NC pieces and once in `once` of those."""
    counts = []
    for p in clean_pieces:
        counts.append(np.asarray(run.ann.ko[p].sum(axis=0)).ravel())
    c = np.array(counts)
    pres = (c > 0).mean(axis=0)
    one = np.where(c > 0, c == 1, False).sum(axis=0) / np.maximum((c > 0).sum(axis=0), 1)
    return (pres >= present) & (one >= once)


def _wmedian(v: np.ndarray, w: np.ndarray) -> float:
    o = np.argsort(v)
    cw = np.cumsum(w[o])
    return float(v[o][np.searchsorted(cw, cw[-1] / 2)])


def features(run: Run, piece: np.ndarray, nn: np.ndarray, sc_mask: np.ndarray) -> np.ndarray:
    """Per-contig features of a piece (len(piece) x len(FEATURES))."""
    L = run.lengths[piece].astype(np.float64)
    w = L / L.sum()
    width = run.emb.shape[1] // run.members
    dist = np.zeros(len(piece))
    for k in range(run.members):
        b = run.emb[piece, k * width : (k + 1) * width]
        centre = (w[:, None] * b).sum(axis=0)
        centre /= max(np.linalg.norm(centre), 1e-9)
        dist += 1 - b @ centre
    dist /= run.members
    med = _wmedian(dist, w)
    rel = dist / max(med, 1e-6)
    rank = np.argsort(np.argsort(dist)) / max(len(piece) - 1, 1)
    inside = np.zeros(len(run.ids), dtype=bool)
    inside[piece] = True
    share = inside[nn[piece]].mean(axis=1)
    lab = run.labels[:, piece]
    stab = np.zeros(len(piece))
    for r in range(lab.shape[0]):
        u, inv = np.unique(lab[r], return_inverse=True)
        main = np.argmax(np.bincount(inv, weights=L))
        stab += inv == main
    stab /= lab.shape[0]
    D = run.logdepth[piece]
    prof = np.array([_wmedian(D[:, j], w) for j in range(D.shape[1])])
    dc = D - D.mean(axis=1, keepdims=True)
    pc = prof - prof.mean()
    corr = (dc @ pc) / np.maximum(np.linalg.norm(dc, axis=1) * np.linalg.norm(pc), 1e-9)
    own = D[np.arange(len(piece)), run.own_col[piece]]
    om = _wmedian(own, w)
    spread = _wmedian(np.abs(own - om), w) + 0.05
    dz = (own - om) / spread
    g = run.gc[piece]
    gm = _wmedian(g, w)
    gz = (g - gm) / (_wmedian(np.abs(g - gm), w) + 0.005)
    ko = run.ann.ko[piece][:, sc_mask]
    ko.data = (ko.data > 0).astype(np.float64)
    total = np.asarray(ko.sum(axis=0)).ravel()
    n_sc = np.asarray(ko.sum(axis=1)).ravel()
    dup = np.asarray(ko @ (total > 1).astype(np.float64)).ravel()
    return np.column_stack([
        dist, rel, rank, share, stab, corr, dz, np.abs(dz), np.abs(gz), dup,
        dup / np.maximum(n_sc, 1), n_sc, np.log10(L), w, np.full(len(piece), np.log10(L.sum())),
    ])  # fmt: skip


def binning(run: Run, pieces: dict) -> dict:
    """{contig id: bin} for a set of pieces, with each piece's small contigs."""
    out = {}
    for key, idx in pieces.items():
        name = f"{key[0]}|{key[1]}"
        for i in idx:
            out[str(run.ids[i])] = name
        for c, _ in run.small.get(key, []):
            out[c] = name
    return out


def save_json(obj, path: Path) -> None:
    path.write_text(json.dumps(obj, indent=1, default=float) + "\n")


def membership_of(run: Run, pieces: list[np.ndarray]) -> sp.csr_matrix:
    rows = np.concatenate([np.full(len(p), i) for i, p in enumerate(pieces)])
    cols = np.concatenate(pieces)
    return sp.csr_matrix((np.ones(len(cols)), (rows, cols)), shape=(len(pieces), len(run.ids)))
