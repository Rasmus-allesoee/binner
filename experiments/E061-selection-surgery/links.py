"""E061 side diagnostic: do read pairs link contigs on CAMI II's gold-standard assemblies?

Read pairs are evidence that markers and v0's features do not use: two contigs joined by
pairs lie next to each other in one genome. E060's per-sample tie classes (`binner depth
sample`, `<sample>.classes.tsv.gz`) already hold them: a pair class with exactly one
placement `(c1, c2)` and c1 != c2 is a template whose mates map uniquely to two
contigs of the same assembly. This counts them per sample and checks them against truth
(dev site only): how many contigs >= 1 kb have a link, and what share of the linked
contig pairs lie in one genome.

Usage: pixi run python experiments/E061-selection-surgery/links.py SITE SAMPLES_DIR
Output: links-<site>.json next to this script.
"""

from __future__ import annotations

import argparse
import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np

from binbench.datasets import load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth

HERE = Path(__file__).resolve().parent
READ_BP = 300.0  # bases of one 2 x 150 bp template


def contig_order(samples_dir: Path) -> list[str]:
    """Contig ids in the SAM header's order (the per-sample depth file's rows)."""
    first = sorted(samples_dir.glob("*.depth.tsv.gz"))[0]
    with gzip.open(first, "rt") as fh:
        next(fh)
        return [line.split("\t", 1)[0] for line in fh]


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("samples_dir", type=Path)
    a = p.parse_args()
    ds = load_registry()[a.site]
    truth = load_truth(ds.path("truth"))
    ids = contig_order(a.samples_dir)
    genome = np.array([truth.contig_genome.get(c, UNKNOWN_GENOME) for c in ids])
    length = np.zeros(len(ids), dtype=np.int64)
    with gzip.open(ds.path("contigs"), "rt") as fh:
        pos = {c: i for i, c in enumerate(ids)}
        current = None
        for line in fh:
            if line.startswith(">"):
                current = pos[line[1:].split()[0]]
            else:
                length[current] += len(line.strip())
    eligible = length >= 1000
    out = {"site": a.site, "samples": {}}
    for path in sorted(a.samples_dir.glob("*.classes.tsv.gz")):
        sample = path.name.split(".")[0]
        links: Counter = Counter()
        templates = 0.0
        with gzip.open(path, "rt") as fh:
            for line in fh:
                b1, b2, placements = line.rstrip("\n").split("\t")
                b1, b2 = float(b1), float(b2)
                n = (b1 + b2) / READ_BP
                templates += n if b2 > 0 else b1 / (READ_BP / 2)
                if b2 == 0 or placements.count(",") != 1:
                    continue
                c1, c2 = (int(x) for x in placements.split(","))
                if c1 != c2:
                    links[(min(c1, c2), max(c1, c2))] += n
        pairs = np.array(list(links.keys()), dtype=np.int64).reshape(-1, 2)
        counts = np.array(list(links.values()))
        both = eligible[pairs[:, 0]] & eligible[pairs[:, 1]] if len(pairs) else np.zeros(0, bool)
        known = (genome[pairs[:, 0]] != UNKNOWN_GENOME) & (genome[pairs[:, 1]] != UNKNOWN_GENOME)
        same = genome[pairs[:, 0]] == genome[pairs[:, 1]]
        strong = counts >= 3
        in_sample = np.array([c.startswith(f"{sample}C") for c in ids])
        linked = np.zeros(len(ids), bool)
        linked[pairs[both & strong].ravel()] = True
        row = {
            "templates": round(templates),
            "linking_templates": round(float(counts.sum())),
            "linked_contig_pairs": int(len(pairs)),
            "pairs_both_eligible": int(both.sum()),
            "pairs_both_eligible_3plus": int((both & strong).sum()),
            "same_genome_share_eligible": round(float(same[both & known].mean()), 4)
            if (both & known).any()
            else None,
            "same_genome_share_eligible_3plus": round(float(same[both & known & strong].mean()), 4)
            if (both & known & strong).any()
            else None,
            "eligible_contigs_in_sample": int((eligible & in_sample).sum()),
            "eligible_contigs_with_3plus_link": int((linked & eligible & in_sample).sum()),
        }
        out["samples"][sample] = row
        print(sample, row, flush=True)
    (HERE / f"links-{a.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
