"""E065's pooled pass: v0 on the linker's pieces, a virtual co-assembly of all samples.

Truth-free: it reads the site's contigs, depth table, the linker's pieces and a logged run's
bins. A genome too shallow in every single sample can still be whole across them. The pass
treats the pieces as one assembly:
1. A piece is left out if `--max-binned` (default 0.5) or more of its contigs' bp is already
   in a bin of the run: those genomes are found.
2. A piece's depth in a sample is the bases its contigs got from that sample over its own
   length (plain columns: tied reads split over all contigs, so the sum over a locus is the
   locus's). The per-assembly EM columns are length-weighted means over its contigs, each
   assembly giving its own estimate. With `--classes DIR` (the samples' saved
   equivalence classes, `S<n>.classes.tsv.gz`), both columns are made again over the
   pieces instead: tied placements on one piece count once, plain splits a read over the
   tied pieces, and one EM per sample runs over all pieces (`binner.depth`).
3. v0 (configs/<CONFIG>.yaml) bins the pieces as a single sample.
4. Every contig of a binned piece that the run left unbinned joins that bin, `pooled_<n>`.
   The harness splits the bin by sample, as for any multi-split binning.

With `--alone` the pass ignores the run's bins: all pieces are binned, and the output holds
the pooled bins only. It shows what the virtual co-assembly does without the per-sample
graphs.

Usage: python pooled.py SITE BASE_LABEL CONFIG LINKER_PREFIX OUT
OUT gets `bins.tsv` (the run's bins plus the new ones), `new-bins.tsv` and `pass/` (v0's
outputs on the pieces). Score with `binbench eval`.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common65 as C  # noqa: E402
from residual import logged  # noqa: E402

from binbench.datasets import load_registry, refs_dir, runs_dir  # noqa: E402
from binner.depth import Classes, depth_columns, read_classes  # noqa: E402
from binner.io import read_bins, write_bins  # noqa: E402
from binner.pipeline import Config, run  # noqa: E402


@njit(cache=True)
def unique_placements(start, c1, c2):
    """Each class's distinct (c1, c2) placements, in place; returns the new starts."""
    new = np.zeros_like(start)
    w = 0
    for k in range(len(start) - 1):
        first = w
        for j in range(start[k], start[k + 1]):
            a, b = c1[j], c2[j]
            for t in range(first, w):
                if c1[t] == a and c2[t] == b:
                    break
            else:
                c1[w], c2[w] = a, b
                w += 1
        new[k + 1] = w
    return new


def depth_from_classes(folder: Path, names: list, ids: list, length, piece, span) -> np.ndarray:
    """Plain and EM depth of every piece, from each sample's classes over the contigs."""
    half = len(names) // 2
    table = np.empty((len(span), len(names)))
    labels = [f"P{i}" for i in range(len(span))]
    for c, name in enumerate(names[:half]):
        got = read_classes(folder / f"{name}.classes.tsv.gz", ids, length.astype(np.int64), "C")
        c1, c2 = piece[got.c1].astype(np.int32), piece[got.c2].astype(np.int32)
        start = unique_placements(got.start, c1, c2)
        one = np.zeros(len(span), dtype=np.int32)
        pooled = Classes(labels, span.astype(np.int64), one, got.bases, start,
                         c1[: start[-1]], c2[: start[-1]])  # fmt: skip
        d = depth_columns(pooled)
        table[:, c], table[:, half + c] = d.plain, d.asm_em
        print(
            f"  {name}: {len(got.bases)} classes, {len(got.c1)} placements on contigs, "
            f"{start[-1]} on pieces, EM {d.stats['iterations']} iterations",
            flush=True,
        )
    return table


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("base")
    p.add_argument("config")
    p.add_argument("prefix")
    p.add_argument("out", type=Path)
    p.add_argument("--max-binned", type=float, default=0.5)
    p.add_argument("--min-contigs", type=int, default=1)
    p.add_argument("--classes", type=Path)
    p.add_argument("--alone", action="store_true")
    p.add_argument("--threads", type=int, default=os.cpu_count())
    a = p.parse_args()
    ds = load_registry()[a.site]
    config = Config.from_yaml(C.ROOT / "configs" / f"{a.config}.yaml")
    base = {}
    if not a.alone:
        base = read_bins(runs_dir() / logged(a.site, a.base) / "binner" / "bins.tsv")
    a.out.mkdir(parents=True, exist_ok=True)
    ids, piece, length, end = [], [], [], []
    with open(a.prefix + ".tsv") as fh:
        next(fh)
        for line in fh:
            name, n, q, offset, _ = line.rstrip("\n").split("\t")
            ids.append(name)
            piece.append(int(q[1:]))
            length.append(int(n))
            end.append(int(offset) + int(n))
    piece, length = np.array(piece), np.array(length, dtype=np.float64)
    k = piece.max() + 1
    span = np.zeros(k)
    np.maximum.at(span, piece, np.array(end, dtype=np.float64))
    total = np.bincount(piece, length, k)
    count = np.bincount(piece, minlength=k)
    binned = np.array([c in base for c in ids])
    taken = np.bincount(piece, length * binned, k) / total
    keep = (span >= config.read_floor()) & (taken < a.max_binned) & (count >= a.min_contigs)
    dep_ids, names, depth = C.read_table(Path(ds.path("depth_sam")), len(ids))
    if dep_ids != ids:
        raise SystemExit("the depth table and the linker's contigs differ in order")
    half = len(names) // 2
    table = np.empty((k, len(names)))
    if a.classes:
        table = depth_from_classes(a.classes, names, ids, length, piece, span)
    else:
        for c in range(len(names)):
            over = span if c < half else total
            table[:, c] = np.bincount(piece, length * depth[:, c], k) / over
    del depth, dep_ids
    readable, long_ = span >= config.read_floor(), span >= config.min_contig_length
    print(f"{a.site}: {k} pieces, {int(readable.sum())} of at least {config.read_floor()} bp; "
          f"{int(keep.sum())} kept ({span[keep].sum() / 1e6:.0f} Mb), {int((keep & long_).sum())} "
          f"of them at least {config.min_contig_length} bp", flush=True)  # fmt: skip
    fasta, tsv = a.out / "pieces.fna", a.out / "pieces-depth.tsv"
    with open(a.prefix + ".fna") as src, open(fasta, "w") as dst:
        for header in src:
            seq = next(src)
            if keep[int(header[2:])]:
                dst.write(header + seq)
    with open(tsv, "w") as fh:
        fh.write("contig_id\t" + "\t".join(names) + "\n")
        for q in np.flatnonzero(keep):
            fh.write(f"P{q}\t" + "\t".join(f"{x:.6f}" for x in table[q]) + "\n")
    result = run(fasta, tsv, config, a.out / "pass", refs_dir=refs_dir(), threads=a.threads)
    bin_of = np.full(k, -1, dtype=np.int64)
    labels = sorted(set(result.binning.values()))
    index = {b: i for i, b in enumerate(labels)}
    for q, b in result.binning.items():
        bin_of[int(q[1:])] = index[b]
    new = {ids[i]: f"pooled_{labels[bin_of[piece[i]]]}"
           for i in np.flatnonzero((bin_of[piece] >= 0) & ~binned)}  # fmt: skip
    write_bins(a.out / "new-bins.tsv", new)
    write_bins(a.out / "bins.tsv", base | new)
    fasta.unlink()
    tsv.unlink()
    print(f"{len(labels)} pooled bins, {len(new)} contigs added; seconds {result.stats['seconds']}")


if __name__ == "__main__":
    main()
