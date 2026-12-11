"""E064 Q4: how much the dev sites overlap, by genome and by species (truth; experiments only).

For every pair of dev sites: the share of site A's genomes whose CAMI genome id also
occurs in site B, and the share of A's species (species taxid from E054's genome-taxonomy
table; genomes without one are left out) that B also holds. The decision rule (README,
Q4) drops a human site from the decision suite only if it shares at least half its
genomes or species with another site, and its verdicts never differed from that site's.

Usage: pixi run python experiments/E064-marine-dev-site/suite.py
Output: suite.json next to this script, and a table on stdout.
"""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

from binbench.datasets import load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth

HERE = Path(__file__).resolve().parent
TAXONOMY = HERE.parents[1] / "data" / "cami2-taxonomy" / "genome-taxonomy.tsv"
SITES = ("cami2-gastrointestinal", "cami2-oral", "cami2-skin", "cami2-marine")


def main() -> None:
    registry = load_registry()
    genomes: dict[str, set[str]] = {}
    listed: dict[str, set[str]] = defaultdict(set)
    with open(TAXONOMY) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            listed[r["site"]].add(r["genome_id"])
    for site in SITES:
        path = registry[site].path("truth")
        if path.exists():
            genomes[site] = set(load_truth(path).contig_genome.values()) - {UNKNOWN_GENOME}
        elif listed[site]:  # no local truth (marine): every genome CAMI lists
            genomes[site] = listed[site]
    species: dict[str, set[str]] = defaultdict(set)
    with open(TAXONOMY) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["site"] in genomes and r["species_taxid"] and r["genome_id"] in genomes[r["site"]]:
                species[r["site"]].add(r["species_taxid"])
    out = {"genomes": {s: len(g) for s, g in genomes.items()},
           "species": {s: len(species[s]) for s in genomes}, "pairs": {}}  # fmt: skip
    print(f"{'A':24s} {'B':24s} {'genomes of A in B':>18s} {'species of A in B':>18s}")
    for a in genomes:
        for b in genomes:
            if a == b:
                continue
            g = len(genomes[a] & genomes[b]) / len(genomes[a])
            sp = len(species[a] & species[b]) / max(len(species[a]), 1)
            out["pairs"][f"{a} in {b}"] = {"genomes": round(g, 3), "species": round(sp, 3)}
            print(f"{a:24s} {b:24s} {g:18.1%} {sp:18.1%}")
    (HERE / "suite.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
