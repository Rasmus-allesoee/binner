"""E069: an oracle taxa file for a real-assembly site, from truth (experiments only).

Each contig the site's truth labels with a genome gets that genome's family, genus and species
names from CAMI's taxonomy (`<data>/cami2-taxonomy/genome-taxonomy.tsv`, E054); chimeric,
ambiguous and unaligned contigs (no genome in the truth) get no taxa, as a classifier that
abstains. The file has the taxa-file contract of `binner.taxonomy` (contig, family, genus,
species), so the product reads it like Metabuli's. It is truth: it stays in scratch, and runs
that use it are labelled as oracles.

Usage: python oracle69.py REAL_DATASET GOLD_SITE OUT.tsv.gz
  (e.g. cami2-oral-megahit cami2-oral scratch/e069/oral/oracle-taxa.tsv.gz)
"""

from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

from binbench.datasets import data_root, load_registry
from binner.taxonomy import write_taxa


def main(real_name: str, site: str, out: str) -> None:
    ranks = {}
    with open(data_root() / "cami2-taxonomy" / "genome-taxonomy.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["site"] == site:
                ranks[row["genome_id"]] = {r: row[r] for r in ("family", "genus", "species")}
    taxa, missing, bp = {}, Counter(), Counter()
    with open(load_registry()[real_name].path("truth")) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header != ["contig_id", "genome_id", "length"]:
            raise SystemExit(f"unexpected truth header {header}")
        for line in fh:
            contig, genome, length = line.rstrip("\n").split("\t")
            if not genome:
                bp["unlabelled"] += int(length)
                continue
            if genome not in ranks:
                missing[genome] += 1
                continue
            names = {r: v for r, v in ranks[genome].items() if v}
            if names:
                taxa[contig] = names
                bp["labelled"] += int(length)
                bp["with_species"] += int(length) * ("species" in names)
    if missing:
        raise SystemExit(
            f"{len(missing)} truth genomes have no taxonomy row, e.g. {next(iter(missing))}"
        )
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    write_taxa(out, taxa)
    species = len({t.get("species") for t in taxa.values()} - {None})
    genera = len({t.get("genus") for t in taxa.values()} - {None})
    print(f"{real_name}: {len(taxa)} contigs with taxa, {species} species, {genera} genera")
    print(f"bp {dict(bp)}")


if __name__ == "__main__":
    main(*sys.argv[1:])
