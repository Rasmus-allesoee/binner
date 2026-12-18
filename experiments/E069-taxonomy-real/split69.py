"""E069: split (or clean) finished bins by taxonomic label (truth-free given a taxa file).

For each bin and sample (bins are scored per sample, and a pooled bin may span samples), the
contigs are grouped by their label at one rank (`binner.taxonomy.read_taxa`). The label holding
most of the group's labelled bp keeps the bin, with every unlabelled contig. Each other label:
- `split`: becomes a bin of its own (`<bin>~<rank><label>`) if its contigs hold at least
  `min_bin_bp`, and otherwise leaves the bin (its contigs are unbinned);
- `clean`: always leaves the bin.
A bin with one label or none is unchanged. Labels never move a contig into another bin.

Usage: python split69.py CONTIGS BINS TAXA RANK MODE OUT [--separator C] [--min-bin-bp 200000]
Writes OUT (contig_id, bin_id) and OUT.json (counts).
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict

import numpy as np

from binner.io import read_bins, read_fasta
from binner.taxonomy import read_taxa


def split_bins(
    bins: dict[str, str],
    labels: np.ndarray,
    lengths: np.ndarray,
    ids: list[str],
    separator: str,
    mode: str,
    min_bin_bp: int,
    tag: str = "",
) -> tuple[dict[str, str], dict]:
    """New {contig: bin}; `ids`, `labels` and `lengths` align (labels -1: none)."""
    if mode not in ("split", "clean"):
        raise ValueError(f"mode must be split or clean, not {mode!r}")
    groups: dict[tuple[str, str], list[int]] = defaultdict(list)
    for i, c in enumerate(ids):
        groups[(bins[c], c.split(separator, 1)[0])].append(i)
    out: dict[str, str] = {}
    stats = {"groups": len(groups), "mixed": 0, "new_bins": 0, "bp_moved": 0, "bp_removed": 0}
    for (b, _), members in groups.items():
        m = np.array(members)
        lab = labels[m]
        known = lab >= 0
        names = np.unique(lab[known])
        if len(names) <= 1:
            for i in m:
                out[ids[i]] = b
            continue
        stats["mixed"] += 1
        bp = np.array([lengths[m][lab == x].sum() for x in names])
        main = names[int(np.argmax(bp))]  # ties: the lowest label number
        for x, total in zip(names.tolist(), bp.tolist(), strict=True):
            rows = m[lab == x]
            if x == main:
                continue
            if mode == "split" and total >= min_bin_bp:
                for i in rows:
                    out[ids[i]] = f"{b}~{tag}{x}"
                stats["new_bins"] += 1
                stats["bp_moved"] += int(total)
            else:
                stats["bp_removed"] += int(total)
        for i in m[(lab == main) | ~known]:
            out[ids[i]] = b
    return out, stats


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("contigs")
    p.add_argument("bins")
    p.add_argument("taxa")
    p.add_argument("rank", choices=("species", "genus", "family"))
    p.add_argument("mode", choices=("split", "clean"))
    p.add_argument("out")
    p.add_argument("--separator", default="C")
    p.add_argument("--min-bin-bp", type=int, default=200_000)
    a = p.parse_args()
    bins = read_bins(a.bins)
    length_of = {name: len(seq) for name, seq in read_fasta(a.contigs) if name in bins}
    ids = list(bins)
    lengths = np.array([length_of[c] for c in ids], dtype=np.int64)
    labels = read_taxa(a.taxa, ids, a.rank)
    out, stats = split_bins(bins, labels, lengths, ids, a.separator, a.mode, a.min_bin_bp,
                            tag=a.rank[0])  # fmt: skip
    stats |= {"rank": a.rank, "mode": a.mode, "binned_in": len(bins), "binned_out": len(out),
              "labelled_binned": int((labels >= 0).sum())}  # fmt: skip
    with open(a.out, "w") as fh:
        fh.write("contig_id\tbin_id\n")
        for c, b in out.items():
            fh.write(f"{c}\t{b}\n")
    with open(a.out + ".json", "w") as fh:
        json.dump(stats, fh, indent=1)
    print(json.dumps(stats))


if __name__ == "__main__":
    main()
