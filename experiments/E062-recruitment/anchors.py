"""E062 R3: cross-assembly anchors (truth-free), and their diagnosis (truth).

Input: `seqtools anchors` output for a site (FracMinHash 31-mers, scaled 20): for every
contig >= 500 bp, the bins of *other* samples sharing its hashes.

Truth-free scores:
- link(B_s, B_t): the share of bin B_s's hashes found in bin B_t (summed over B_s's
  contigs' hits; a contig's hashes count once per bin);
- for an unbinned contig c of sample s: anchor(c, B_s) = max over bins B_t of other
  samples of containment(c in B_t) x link(B_s, B_t). The anchored bins of c are those
  with anchor >= `min_anchor`.

`anchored(u, path)` returns, per universe row, the top anchored bin, its anchor score
and the runner-up's (from a different bin). `main` (truth) reports, for unbinned
contigs whose copy has a bin (targets) and for the others, how often the top anchored
bin is the right one, by length band.

Usage: pixi run python experiments/E062-recruitment/anchors.py SITE
"""

from __future__ import annotations

import sys
from collections import defaultdict

import numpy as np

import recruit as R
from common import SCRATCH, best_bin, load


def read_anchors(u, path):
    """rows, hashes per row, and hits {row: [(bin index, shared)]} for universe rows."""
    row = {c: i for i, c in enumerate(u.ids)}
    bin_index = {b: i for i, b in enumerate(u.bin_names)}
    hashes = np.zeros(u.n)
    hits: dict[int, list] = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            c, _, h, hit = line.rstrip("\n").split("\t")
            i = row.get(c)
            if i is None:
                continue
            hashes[i] = int(h)
            if hit:
                hits[i] = [(bin_index[b], int(n)) for b, n in (x.rsplit(":", 1) for x in hit.split(","))]
    return hashes, hits


def links(u, hashes, hits) -> dict:
    """link[(B_s, B_t)] = share of B_s's hashes found in B_t."""
    shared = defaultdict(float)
    total = np.zeros(len(u.bin_names))
    for i in np.flatnonzero(u.bin >= 0):
        total[u.bin[i]] += hashes[i]
        for bt, n in hits.get(int(i), ()):
            shared[(int(u.bin[i]), bt)] += n
    return {k: v / total[k[0]] for k, v in shared.items() if total[k[0]] > 0}


def anchored(u, hashes, hits, link, rows) -> dict:
    """Per row: top anchored bin of its sample, its score, the runner-up's score."""
    by_t = defaultdict(list)  # B_t -> [(B_s, link)]
    for (bs, bt), v in link.items():
        by_t[bt].append((bs, v))
    best = np.full(len(rows), -1, dtype=np.int64)
    top = np.zeros(len(rows))
    second = np.zeros(len(rows))
    for k, i in enumerate(rows):
        h = hashes[i]
        if h <= 0 or i not in hits:
            continue
        score = defaultdict(float)
        for bt, n in hits[i]:
            cont = n / h
            for bs, v in by_t.get(bt, ()):
                if u.bin_sample[bs] == u.sample[i]:
                    score[bs] = max(score[bs], cont * v)
        if not score:
            continue
        ranked = sorted(score.items(), key=lambda kv: -kv[1])
        best[k], top[k] = ranked[0]
        second[k] = ranked[1][1] if len(ranked) > 1 else 0.0
    return {"best": best, "score": top, "second": second}


def main(site: str) -> None:
    u = load(site)
    hashes, hits = read_anchors(u, SCRATCH / site / "anchors.tsv")
    link = links(u, hashes, hits)
    rows = np.flatnonzero((u.bin < 0) & (u.lengths >= 500))
    an = anchored(u, hashes, hits, link, rows)
    bb = best_bin(u)
    target = np.array([bb.get(c, -1) if c >= 0 else -1 for c in u.copy[rows]])
    band = R.band_of(u.lengths[rows])
    bp = u.lengths[rows].astype(float)
    for name, sel in (("targets", target >= 0), ("non-targets", target < 0)):
        print(site, name, f"{bp[sel].sum() / 1e6:.1f} Mb")
        for thr in (0.3, 0.5, 0.7):
            for ratio in (0.0, 0.8):
                acc = sel & (an["score"] >= thr) & (an["second"] <= ratio * an["score"] + (ratio == 0) * 1e9)
                right = acc & (an["best"] == target)
                print(f"  anchor >= {thr}, runner-up <= {ratio or 'any'} x: anchored "
                      f"{bp[acc].sum() / 1e6:.1f} Mb, right bin {bp[right].sum() / 1e6:.1f} Mb; "
                      "by band (right/anchored Mb): "
                      + " ".join(f"{b}:{bp[right & (band == b)].sum() / 1e6:.1f}/"
                                 f"{bp[acc & (band == b)].sum() / 1e6:.1f}" for b in range(6)))


if __name__ == "__main__":
    main(sys.argv[1])
