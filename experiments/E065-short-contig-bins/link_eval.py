"""E065: how right are the linker's pieces, and what do they make reachable? (truth)

Usage: python link_eval.py SITE LINKER_PREFIX
Reads PREFIX.tsv and PREFIX.links.tsv. Reports the share of links that join contigs of one
genome, by kind and overlap length; the bp purity of pieces of several contigs; and, per
genome class, how many genomes are reachable (over 90% of a copy's bp, at least 200 kb) when
a contig counts with the length of its piece. Output: links-<site>.json beside this script.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common65 as C  # noqa: E402

OVERLAPS = (31, 50, 75, 100, 150, 250, 500, 10**9)


def read_pieces(prefix: str, s: C.Site) -> tuple[np.ndarray, np.ndarray]:
    """Piece number per contig (truth's order) and each piece's length in bp."""
    piece = np.empty(s.n, dtype=np.int64)
    end = np.empty(s.n, dtype=np.int64)
    with open(prefix + ".tsv") as fh:
        next(fh)
        for i, line in enumerate(fh):
            name, length, p, offset, _ = line.rstrip("\n").split("\t")
            if name != s.ids[i]:
                raise SystemExit("the linker's contigs are not in truth's order")
            piece[i], end[i] = int(p[1:]), int(offset) + int(length)
    span = np.zeros(piece.max() + 1, dtype=np.int64)
    np.maximum.at(span, piece, end)
    return piece, span


def main(site: str, prefix: str) -> None:
    s = C.load(site, sequences=False)
    cp = C.copies(s)
    out: dict = {"site": site}
    where = {c: i for i, c in enumerate(s.ids)}
    rows = []
    with open(prefix + ".links.tsv") as fh:
        for line in fh:
            a, b, kind, n = line.rstrip("\n").split("\t")
            rows.append((where[a], where[b], kind == "in", int(n)))
    link = np.array(rows, dtype=np.int64).reshape(-1, 4)
    del rows, where
    right = s.genome[link[:, 0]] == s.genome[link[:, 1]]
    print(f"{len(link)} links, {right.mean():.4f} within one genome")
    for kind, name in ((1, "containment"), (0, "dovetail")):
        for lo, hi in zip(OVERLAPS, OVERLAPS[1:], strict=False):
            m = (link[:, 2] == kind) & (link[:, 3] >= lo) & (link[:, 3] < hi)
            if m.any():
                out[f"{name} {lo}"] = [int(m.sum()), float(right[m].mean())]
                print(f"  {name:11s} {lo:4d}+ bp: {m.sum():9d} links, right {right[m].mean():.4f}")
    piece, span = read_pieces(prefix, s)
    n = s.length.astype(np.float64)
    key = piece * (len(s.genome_names) + 1) + s.genome + 1
    uniq, inv = np.unique(key, return_inverse=True)
    bp = np.bincount(inv, n)
    best = np.zeros(len(span))
    np.maximum.at(best, uniq // (len(s.genome_names) + 1), bp)
    total = np.bincount(piece, n, len(span))
    many = np.bincount(piece, minlength=len(span)) > 1
    out["purity"] = float(best[many].sum() / total[many].sum())
    out["pieces"] = [len(span), int(many.sum())]
    mixed = int((best[many] < total[many]).sum())
    print(f"{many.sum()} pieces of several contigs hold {total[many].sum() / 1e6:.0f} Mb; "
          f"bp purity {out['purity']:.4f}; {mixed} hold more than one genome")  # fmt: skip
    cls = np.full(len(s.genome_names), 3)
    np.minimum.at(cls, s.copy_genome, cp["class"])
    ok = s.copy >= 0
    for kind, size in (("contig", s.length), ("piece", span[piece])):
        for floor in (500, 1000, 2500):
            b = np.bincount(s.copy[ok], n[ok] * (size[ok] >= floor), len(cp["size"]))
            reach = (b > 0.9 * cp["size"]) & (b >= C.FLOOR_BP)
            got = np.unique(s.copy_genome[reach])
            by = np.bincount(cls[got], minlength=4).tolist()
            out[f"reachable {kind} {floor}"] = [len(got), by]
            print(f"  reachable with {kind}s >= {floor}: {len(got)} genomes, by class {by}")
    (C.HERE / f"links-{site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
