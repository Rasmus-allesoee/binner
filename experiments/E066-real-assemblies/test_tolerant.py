"""E066: checks of tolerant.py in simulation (no benchmark data).

1. On error-free contigs, eps = 0 and hang = 0 give the exact linker's pieces.
2. With substitutions and indels in every contig, the piece length that half of the bp sits
   in, for the exact linker and the tolerant one.
3. Two strains (a share of positions differs) in the same eight samples: links that join
   contigs of different strains.

Usage: python test_tolerant.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "src"))

import tolerant as T  # noqa: E402

from binner import link as L  # noqa: E402

GENOME, FRAGMENT, SAMPLES = 400_000, 270, 8


def mutate(rng, x, subs, indels):
    x = x.copy()
    w = np.flatnonzero(rng.random(len(x)) < subs)
    x[w] = (x[w] + rng.integers(1, 4, len(w))) % 4
    if indels:
        out, last = [], 0
        for p in np.sort(rng.choice(len(x), rng.binomial(len(x), indels), replace=False)):
            out.append(x[last:p])
            if rng.random() < 0.5:
                out.append(rng.integers(0, 4, rng.integers(1, 4)).astype(x.dtype))
                last = p
            else:
                last = min(len(x), p + rng.integers(1, 4))
        out.append(x[last:])
        x = np.concatenate(out)
    return x


def assemble(rng, genome, coverage, floor, subs, indels, label):
    """Contigs of one sample: read-covered stretches of at least `floor` fragments."""
    start = rng.integers(0, len(genome) - FRAGMENT, int(coverage * len(genome) / FRAGMENT))
    depth = np.zeros(len(genome) + 1, dtype=np.int64)
    np.add.at(depth, start, 1)
    np.add.at(depth, start + FRAGMENT, -1)
    ok = np.concatenate([[False], np.cumsum(depth)[:-1] >= floor, [False]])
    lo, hi = np.flatnonzero(~ok[:-1] & ok[1:]), np.flatnonzero(ok[:-1] & ~ok[1:])
    out = []
    for a, b in zip(lo, hi, strict=True):
        if b - a >= 200:
            piece = mutate(rng, genome[a:b], subs, indels)
            if rng.random() < 0.5:  # either strand
                piece = (3 - piece)[::-1]
            out.append((piece, label))
    return out


def contigs_of(groups):
    seqs, sample, label = [], [], []
    for s, group in enumerate(groups):
        for piece, lab in group:
            seqs.append(piece.astype(np.uint8))
            sample.append(s)
            label.append(lab)
    length = np.array([len(x) for x in seqs])
    start = np.concatenate([[0], np.cumsum(length)]).astype(np.int64)
    names = [f"S{s}C{i}" for i, s in enumerate(sample)]
    c = L.Contigs(names, np.array(sample, dtype=np.int32), start, np.concatenate(seqs))
    return c, np.array(label)


def n50(pieces, length):
    span = pieces.span[pieces.piece].astype(float)
    order = np.argsort(-span)
    cum = np.cumsum(length[order].astype(float))
    return int(span[order][np.searchsorted(cum, cum[-1] / 2)])


def same_partition(a, b) -> bool:
    pairs = set(zip(a.piece.tolist(), b.piece.tolist(), strict=True))
    return len(pairs) == len(set(a.piece.tolist())) == len(set(b.piece.tolist()))


def main() -> None:
    rng = np.random.default_rng(7)
    genome = rng.integers(0, 4, GENOME).astype(np.uint8)
    # 1. error-free: the same pieces as the exact linker
    groups = [assemble(rng, genome, rng.uniform(1, 4), 2, 0, 0, 0) for _ in range(SAMPLES)]
    c, _ = contigs_of(groups)
    exact, tol = L.link(c), T.link(c, 0.0, hang=0)
    same = same_partition(exact, tol) and np.array_equal(exact.span, tol.span)
    print(f"1. error-free, eps 0: same pieces as binner.link: {same}; "
          f"{exact.stats['links']} and {tol.stats['links']} links")  # fmt: skip
    if not same:
        raise SystemExit(1)
    # 2. errors
    print("2. coverage 2-5x, floor 2 fragments: bp-N50 of contigs -> exact -> tolerant")
    for subs, indels in ((1e-4, 0), (1e-3, 0), (1e-3, 1e-4), (3e-3, 2e-4)):
        groups = [assemble(rng, genome, rng.uniform(2, 5), 2, subs, indels, 0)
                  for _ in range(SAMPLES)]  # fmt: skip
        c, _ = contigs_of(groups)
        w = c.length.astype(float)
        none = L.Pieces(np.arange(len(w)), np.zeros(len(w), int), np.zeros(len(w), bool),
                        c.length.copy())  # fmt: skip
        for eps in (0.002, 0.005):
            tol = T.link(c, eps)
            print(f"   subs {subs * 1000:.1f}/kb, indels {indels * 1000:.1f}/kb, eps {eps}: "
                  f"{n50(none, w)} -> {n50(L.link(c), w)} -> {n50(tol, w)} "
                  f"({tol.stats['overlaps_with_edits']} overlaps with edits)")  # fmt: skip
    # 3. strains: in every sample, or one strain per half of the samples
    print("3. two strains: mixed pieces (pieces of several contigs) for exact, eps 0.002, 0.005")
    for where in ("every sample", "apart"):
        for diverged in (0.003, 0.01, 0.03):
            other = mutate(rng, genome, diverged, 0)
            groups = []
            for s in range(SAMPLES):
                g = []
                if where == "every sample" or s < SAMPLES // 2:
                    g += assemble(rng, genome, rng.uniform(2, 5), 2, 1e-3, 0, 0)
                if where == "every sample" or s >= SAMPLES // 2:
                    g += assemble(rng, other, rng.uniform(2, 5), 2, 1e-3, 0, 1)
                groups.append(g)
            c, label = contigs_of(groups)
            out = []
            for p in (L.link(c), T.link(c, 0.002), T.link(c, 0.005)):
                many = np.bincount(p.piece) > 1
                mixed = sum(len(set(label[p.piece == k])) > 1 for k in np.flatnonzero(many))
                out.append(f"{mixed}/{int(many.sum())}")
            print(f"   {where}, strains {diverged * 100:.1f}% apart: {' '.join(out)}")


if __name__ == "__main__":
    main()
