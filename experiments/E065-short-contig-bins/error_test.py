"""E065: what contig errors, strain differences and a real assembler's floor do to linking.

A simulation only (no benchmark data): one 1 Mb genome in eight samples at a fragment
coverage drawn from a range, contigs cut where coverage falls below `depth_floor` fragments
(1 is a gold standard; a real assembler needs about 2-3, because it drops k-mers seen once),
with random substitutions at a given rate in every contig (assembly errors, or each
sample's own strain). Reported: the share of the genome that the samples' contigs cover
together, and the piece length that half of the contigs' bp sits in, before and after linking.

Usage: python error_test.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from binner import link as L  # noqa: E402

GENOME, FRAGMENT, SAMPLES = 1_000_000, 270, 8


def contigs(rng, genome, coverage, depth_floor, rate):
    start = rng.integers(0, len(genome) - FRAGMENT, int(coverage * len(genome) / FRAGMENT))
    depth = np.zeros(len(genome) + 1, dtype=np.int64)
    np.add.at(depth, start, 1)
    np.add.at(depth, start + FRAGMENT, -1)
    ok = np.concatenate([[False], np.cumsum(depth)[:-1] >= depth_floor, [False]])
    lo, hi = np.flatnonzero(~ok[:-1] & ok[1:]), np.flatnonzero(ok[:-1] & ~ok[1:])
    for a, b in zip(lo, hi, strict=True):
        if b - a >= 200:
            piece = genome[a:b].copy()
            wrong = np.flatnonzero(rng.random(b - a) < rate)
            piece[wrong] = (piece[wrong] + rng.integers(1, 4, len(wrong))) % 4
            yield a, b, piece


def n50(length, weight):
    order = np.argsort(-length)
    return int(length[order][np.searchsorted(np.cumsum(weight[order]), weight.sum() / 2)])


def main() -> None:
    print("coverage  floor  errors/kb  covered by all   bp-N50: contigs -> pieces   ambiguous ends")
    for (low, high), floor in (((0.7, 2.0), 1), ((2.0, 5.0), 2), ((2.0, 5.0), 3), ((4.0, 8.0), 3)):
        for rate in (0.0, 1e-4, 1e-3, 5e-3):
            rng = np.random.default_rng(1)
            genome = rng.integers(0, 4, GENOME).astype(np.uint8)
            seqs, sample, covered = [], [], np.zeros(GENOME, dtype=bool)
            for s in range(SAMPLES):
                for a, b, piece in contigs(rng, genome, rng.uniform(low, high), floor, rate):
                    seqs.append(piece)
                    sample.append(s)
                    covered[a:b] = True
            length = np.array([len(x) for x in seqs])
            start = np.concatenate([[0], np.cumsum(length)])
            names = [f"S{s}C{i}" for i, s in enumerate(sample)]
            codes = np.array(sample, dtype=np.int32)
            c = L.Contigs(names, codes, start, np.concatenate(seqs))
            p = L.link(c)
            w = length.astype(float)
            print(f"{low}-{high:<5} {floor:5d}  {rate * 1000:9.1f}  {covered.mean():14.3f}   "
                  f"{n50(length, w):12d} -> {n50(p.span[p.piece], w):8d}   "
                  f"{p.stats['ambiguous_ends'] / (2 * len(length)):.2f}", flush=True)  # fmt: skip


if __name__ == "__main__":
    main()
