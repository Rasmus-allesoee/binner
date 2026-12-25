"""Label recruitment for the taxonomy mode (E076, `taxonomy_recruit`): T-rec.

The taxonomy split (E069) takes contigs of another genus out of a bin; this stage adds the
converse. After the split, each unbinned contig of the pool (every contig long enough to have
features) joins the nearest bin of its own sample if all five tests pass:

1. label: its species (the taxa file) is the bin's majority species, by labelled bp;
2. markers: it carries no marker family the bin already holds (no duplicated single-copy gene);
3. depth: its own-sample log depth lies no further from the bin's median, in units of the bin's
   median absolute deviation (+ 0.05), than the 95th percentile of the bin's own contigs
   (E071: a genome's own-sample depth is stable along it);
4. neighbourhood: the bin holds at least half of the contig's binned 20 nearest same-sample
   neighbours in the feature space (E076 iteration 9; it keeps other strains out);
5. redundancy: at most 20% of the contig aligns (minimap2 asm20; blocks of at least 300 bp at
   identity >= 0.9, their query spans summed) to the bin's own contigs. A contig that does is
   another strain's copy of a region the bin already has, or a repeat.

A bin here is one (bin, sample) piece holding at least 100 kb of pool contigs. Nearest means
the cosine distance to the piece's length-weighted centroid, averaged over an ensemble's
members (each member block is L2-normalised first). Every test reads the bins as the split
left them, so the order of contigs does not matter, and each contig is tried against its
nearest piece only.

Inputs: the binning (contig -> bin), the pool (ids, lengths, sample codes, the feature matrix
and its member count), species labels per pool contig (`binner.taxonomy.read_taxa`, -1 for
none), marker copies per pool contig (CSR counts), each pool contig's own-sample depth, and
the contigs FASTA (read again for test 5). Output: the new binning, stats, and the
(contig, bin) pairs added. Test 5 needs minimap2 on PATH (the default pixi environment).

E076 measured it on the default's bins (Mac, `checkm2-counts`): the cohort 319 -> 326 NC (held
out 191 -> 198), Oral real 75 NC at purity 0.8447 -> 0.8405.
"""

from __future__ import annotations

import contextlib
import shutil
import subprocess
import tempfile
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import sparse

from binner.io import read_fasta

NEIGHBOURS = 20
MIN_PIECE_BP = 100_000
MAJORITY = 0.5
DEPTH_PERCENTILE = 95.0
DEPTH_FLOOR = 0.05
VETO_COVERAGE = 0.2
VETO_IDENTITY = 0.9
VETO_BLOCK = 300


def _wmedian(v: np.ndarray, w: np.ndarray) -> float:
    o = np.argsort(v, kind="stable")
    cw = np.cumsum(w[o])
    return float(v[o][np.searchsorted(cw, cw[-1] / 2)])


def normalised_blocks(x: np.ndarray, members: int) -> np.ndarray:
    """The feature matrix with each member's block scaled to unit length (float32)."""
    if members < 1 or x.shape[1] % members:
        raise ValueError(f"{x.shape[1]} feature columns do not split into {members} members")
    width = x.shape[1] // members
    out = np.empty(x.shape, dtype=np.float32)
    for m in range(members):
        b = np.asarray(x[:, m * width : (m + 1) * width], dtype=np.float32)
        out[:, m * width : (m + 1) * width] = b / np.maximum(
            np.linalg.norm(b, axis=1, keepdims=True), 1e-9
        )
    return out


def own_sample_depth(names: list[str], values: np.ndarray, samples: np.ndarray,
                     sample_names) -> np.ndarray:  # fmt: skip
    """log1p of each contig's depth in its own sample's column (named as the sample)."""
    col = {s: j for j, s in enumerate(names)}
    missing = [s for s in sample_names if s not in col]
    if missing:
        raise ValueError(f"the depth table has no column for samples {missing[:3]}")
    own = np.array([col[s] for s in sample_names])[samples]
    return np.log1p(values[np.arange(len(samples)), own])


def label_candidates(
    binning: dict[str, str],
    ids: list[str],
    lengths: np.ndarray,
    samples: np.ndarray,
    x: np.ndarray,
    members: int,
    species: np.ndarray,
    marker_counts: sparse.spmatrix,
    own_depth: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, list[tuple[str, int]], dict]:
    """Tests 1-4: (pool contig indices, their piece indices, the pieces, stats).

    Pieces are (bin, sample) with at least `MIN_PIECE_BP` of pool contigs.
    """
    n = len(ids)
    xn = normalised_blocks(x, members)
    lengths = np.asarray(lengths, dtype=np.int64)
    key_of: dict[tuple[str, int], int] = {}
    piece_of = np.full(n, -1, dtype=np.int64)
    binned = np.zeros(n, dtype=bool)
    for i, c in enumerate(ids):
        b = binning.get(c)
        if b is not None:
            binned[i] = True
            piece_of[i] = key_of.setdefault((b, int(samples[i])), len(key_of))
    keys = list(key_of)
    bp = np.bincount(piece_of[binned], weights=lengths[binned], minlength=len(keys))
    target = bp >= MIN_PIECE_BP
    renum = np.full(len(keys), -1, dtype=np.int64)
    renum[target] = np.arange(int(target.sum()))
    pieces = [k for k, t in zip(keys, target, strict=True) if t]
    owner = np.where(piece_of >= 0, renum[np.maximum(piece_of, 0)], -1)
    stats = {"pieces": len(pieces), "unbinned": int((~binned).sum())}
    if not pieces:
        return np.zeros(0, np.int64), np.zeros(0, np.int64), pieces, stats

    counts = sparse.csr_matrix(marker_counts)
    counts.data = (counts.data > 0).astype(np.float64)
    cen = np.zeros((len(pieces), xn.shape[1]), dtype=np.float32)
    sp_major = np.full(len(pieces), -1, dtype=np.int64)
    held = []
    d_med, d_mad, d_q = np.zeros(len(pieces)), np.zeros(len(pieces)), np.zeros(len(pieces))
    width = xn.shape[1] // members
    members_of = defaultdict(list)
    for i in np.flatnonzero(owner >= 0):
        members_of[owner[i]].append(i)
    for p in range(len(pieces)):
        idx = np.array(members_of[p], dtype=np.int64)
        w = lengths[idx].astype(np.float64)
        w /= w.sum()
        for m in range(members):
            c = (w[:, None] * xn[idx, m * width : (m + 1) * width]).sum(axis=0)
            cen[p, m * width : (m + 1) * width] = c / max(float(np.linalg.norm(c)), 1e-9)
        lab = species[idx]
        if (lab >= 0).any():
            sp_major[p] = int(np.bincount(lab[lab >= 0], weights=lengths[idx][lab >= 0]).argmax())
        held.append(np.asarray(counts[idx].sum(axis=0)).ravel() > 0)
        own = own_depth[idx]
        d_med[p] = _wmedian(own, w)
        d_mad[p] = _wmedian(np.abs(own - d_med[p]), w) + DEPTH_FLOOR
        d_q[p] = np.percentile(np.abs(own - d_med[p]) / d_mad[p], DEPTH_PERCENTILE)
    held = np.array(held)
    psample = np.array([s for _, s in pieces], dtype=np.int64)

    cand_i, cand_p = [], []
    for s in np.unique(samples[~binned]):
        ci = np.flatnonzero(~binned & (samples == s) & (species >= 0))
        ps = np.flatnonzero(psample == s)
        if len(ci) == 0 or len(ps) == 0:
            continue
        sim = xn[ci] @ cen[ps].T
        cand_i.append(ci)
        cand_p.append(ps[np.argmax(sim, axis=1)])
    if not cand_i:
        return np.zeros(0, np.int64), np.zeros(0, np.int64), pieces, stats
    i = np.concatenate(cand_i)
    p = np.concatenate(cand_p)
    stats["labelled_unbinned"] = len(i)
    ok = species[i] == sp_major[p]  # 1. label
    stats["label"] = int(ok.sum())
    dup = np.asarray(counts[i].multiply(held[p]).sum(axis=1)).ravel() > 0
    ok &= ~dup  # 2. markers
    stats["markers"] = int(ok.sum())
    ok &= np.abs(own_depth[i] - d_med[p]) / d_mad[p] <= d_q[p]  # 3. depth
    stats["depth"] = int(ok.sum())
    i, p = i[ok], p[ok]
    keep = np.zeros(len(i), dtype=bool)  # 4. neighbourhood, for the survivors only
    for s in np.unique(samples[i]):
        rows = np.flatnonzero(samples[i] == s)
        pool = np.flatnonzero(samples == s)
        if len(pool) <= NEIGHBOURS:
            continue
        pos = np.searchsorted(pool, i[rows])
        for a in range(0, len(rows), 1024):
            r = rows[a : a + 1024]
            sim = xn[i[r]] @ xn[pool].T
            sim[np.arange(len(r)), pos[a : a + 1024]] = -np.inf
            nn = pool[np.argpartition(-sim, NEIGHBOURS, axis=1)[:, :NEIGHBOURS]]
            share = (owner[nn] == p[r][:, None]).sum(axis=1)
            bin_n = binned[nn].sum(axis=1)
            keep[r] = (bin_n > 0) & (share >= MAJORITY * bin_n)
    stats["neighbourhood"] = int(keep.sum())
    return i[keep], p[keep], pieces, stats


def self_redundant(
    i: np.ndarray,
    p: np.ndarray,
    pieces: list[tuple[str, int]],
    ids: list[str],
    binning: dict[str, str],
    samples: np.ndarray,
    contigs_path: str | Path,
    *,
    threads: int = 1,
) -> np.ndarray:
    """Test 5: True where contig i aligns over >= 20% of its length to piece p's contigs."""
    out = np.zeros(len(i), dtype=bool)
    if len(i) == 0:
        return out
    exe = shutil.which("minimap2")
    if exe is None:
        raise RuntimeError("taxonomy_recruit needs minimap2 on PATH (the default pixi environment)")
    piece_index = {k: q for q, k in enumerate(pieces)}
    target_piece = {}
    for a, c in enumerate(ids):
        b = binning.get(c)
        if b is not None:
            q = piece_index.get((b, int(samples[a])))
            if q is not None:
                target_piece[c] = q
    query_piece = {ids[a]: int(q) for a, q in zip(i.tolist(), p.tolist(), strict=True)}
    by_sample_t = defaultdict(list)
    by_sample_q = defaultdict(list)
    with tempfile.TemporaryDirectory(prefix="taxrecruit-") as tmp:
        with contextlib.ExitStack() as stack:
            files = {}
            for name, seq in read_fasta(contigs_path):
                if name in query_piece:
                    s, kind = pieces[query_piece[name]][1], "q"
                elif name in target_piece:
                    s, kind = pieces[target_piece[name]][1], "t"
                else:
                    continue
                if (s, kind) not in files:
                    path = Path(tmp) / f"{kind}{s}.fa"
                    files[(s, kind)] = stack.enter_context(open(path, "w"))
                files[(s, kind)].write(f">{name}\n{seq}\n")
                (by_sample_q if kind == "q" else by_sample_t)[s].append(name)
        cov: dict[str, int] = defaultdict(int)
        qlen: dict[str, int] = {}
        for s in sorted(by_sample_q):
            if s not in by_sample_t:
                continue
            cmd = [exe, "-x", "asm20", "-c", "--secondary=no", "-t", str(max(1, threads)),
                   str(Path(tmp) / f"t{s}.fa"), str(Path(tmp) / f"q{s}.fa")]  # fmt: skip
            res = subprocess.run(cmd, capture_output=True, text=True, check=True)
            for line in res.stdout.splitlines():
                f = line.split("\t")
                block, match = int(f[10]), int(f[9])
                if block < VETO_BLOCK or match < VETO_IDENTITY * block:
                    continue
                if target_piece.get(f[5]) != query_piece[f[0]]:
                    continue
                qlen[f[0]] = int(f[1])
                cov[f[0]] += int(f[3]) - int(f[2])
    for a, c in enumerate(ids[k] for k in i.tolist()):
        if c in cov:
            out[a] = min(1.0, cov[c] / qlen[c]) >= VETO_COVERAGE
    return out


def recruit_by_label(
    binning: dict[str, str],
    ids: list[str],
    lengths: np.ndarray,
    samples: np.ndarray,
    x: np.ndarray,
    members: int,
    species: np.ndarray,
    marker_counts: sparse.spmatrix,
    own_depth: np.ndarray,
    contigs_path: str | Path,
    *,
    threads: int = 1,
) -> tuple[dict[str, str], dict, list[tuple[str, str]]]:
    """All five tests; returns (new binning, stats, the (contig, bin) pairs added)."""
    t0 = time.perf_counter()
    i, p, pieces, stats = label_candidates(
        binning, ids, lengths, samples, x, members, species, marker_counts, own_depth
    )
    stats["seconds_label"] = round(time.perf_counter() - t0, 3)
    t0 = time.perf_counter()
    red = self_redundant(i, p, pieces, ids, binning, samples, contigs_path, threads=threads)
    stats["seconds_align"] = round(time.perf_counter() - t0, 3)
    i, p = i[~red], p[~red]
    out = dict(binning)
    added = []
    for a, q in zip(i.tolist(), p.tolist(), strict=True):
        out[ids[a]] = pieces[q][0]
        added.append((ids[a], pieces[q][0]))
    stats.update(redundancy=len(added), added=len(added),
                 bp_added=int(np.asarray(lengths)[i].sum()))  # fmt: skip
    return out, stats, added
