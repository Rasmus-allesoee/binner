"""E069: how good are a taxa file's labels on a real-assembly site? (truth; as E055/E056)

For the contigs >= 500 bp of a real-assembly dataset (the product's read floor), from a taxa
file (`binner taxa --metabuli`, with Metabuli's precision floors) and, for scores, its
classification:
- coverage: the share of bp with a label at genus and species, by contig length;
- consistency (majority-mapped, E055): each predicted taxon is mapped to the truth taxon
  (CAMI's NCBI taxonomy) holding most of its bp; the share of labelled bp of truth-labelled
  contigs whose mapped taxon is their own, by rank and length. Name agreement is not used:
  GTDB renames and splits NCBI taxa;
- copy splits: per genome copy (genome and sample) with at least 100 kb labelled, the bp
  share of its majority label; copies below 90% are split by the labels;
- reference overlap: Metabuli's score over species-labelled bp (median, quartiles).

Usage: python labels69.py REAL_DATASET GOLD_SITE TAXA CLASSIFICATIONS|- OUT_JSON
"""

from __future__ import annotations

import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from binbench.datasets import data_root, load_registry
from binner.io import read_fasta
from binner.taxonomy import read_taxa

LENGTHS = ((500, 1000), (1000, 2500), (2500, 10000), (10000, 10**10))


def main(real_name: str, site: str, taxa_path: str, cls_path: str, out: str) -> None:
    ds = load_registry()[real_name]
    names, lengths = [], []
    for n, s in read_fasta(ds.path("contigs")):
        if len(s) >= 500:
            names.append(n)
            lengths.append(len(s))
    lengths = np.array(lengths, dtype=np.int64)
    where = {c: i for i, c in enumerate(names)}
    genome = np.full(len(names), "", dtype=object)
    with open(ds.path("truth")) as fh:
        fh.readline()
        for line in fh:
            c, g, _ = line.rstrip("\n").split("\t")
            i = where.get(c)
            if i is not None:
                genome[i] = g
    ranks = {}
    with open(data_root() / "cami2-taxonomy" / "genome-taxonomy.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["site"] == site:
                ranks[row["genome_id"]] = row
    score = np.full(len(names), np.nan)
    with gzip.open(cls_path, "rt") if cls_path != "-" else open(__file__) as fh:  # "-": none
        for line in fh if cls_path != "-" else ():
            if line.startswith("#"):
                continue
            f = line.split("\t")
            i = where.get(f[1])
            if i is not None:
                score[i] = float(f[4])
    lbin = np.searchsorted([lo for lo, _ in LENGTHS], lengths, side="right") - 1
    total = lengths.sum()
    known = genome != ""
    report: dict = {"dataset": real_name, "taxa": taxa_path, "contigs": len(names),
                    "bp": int(total), "coverage_bp": {}, "consistency_bp": {},
                    "splits": {}}  # fmt: skip
    for rank in ("genus", "species"):
        lab = read_taxa(taxa_path, names, rank)
        has = lab >= 0
        report["coverage_bp"][rank] = {"all": round(float(lengths[has].sum() / total), 4)} | {
            f"{lo}-{hi}": round(float(lengths[has & (lbin == b)].sum()
                                      / lengths[lbin == b].sum()), 4)
            for b, (lo, hi) in enumerate(LENGTHS)
        }  # fmt: skip
        truth = np.array([ranks[g][f"{rank}_taxid"] if g else "" for g in genome])
        use = has & known
        bp = defaultdict(lambda: defaultdict(int))
        for i in np.flatnonzero(use):
            bp[lab[i]][truth[i]] += int(lengths[i])
        target = {p: max(d, key=d.get) for p, d in bp.items()}
        hit = np.array([use[i] and target[lab[i]] == truth[i] for i in range(len(names))])
        report["consistency_bp"][rank] = {
            "all": round(float(lengths[hit].sum() / lengths[use].sum()), 4)} | {
            f"{lo}-{hi}": round(float(lengths[hit & (lbin == b)].sum()
                                      / max(1, lengths[use & (lbin == b)].sum())), 4)
            for b, (lo, hi) in enumerate(LENGTHS)
        }  # fmt: skip
        copies = defaultdict(lambda: defaultdict(int))
        for i in np.flatnonzero(use):
            copies[(names[i].split("C", 1)[0], genome[i])][lab[i]] += int(lengths[i])
        shares = {k: max(v.values()) / sum(v.values()) for k, v in copies.items()
                  if sum(v.values()) >= 100_000}  # fmt: skip
        split = [k for k, s in shares.items() if s < 0.9]
        species_of = defaultdict(int)
        for _, g in split:
            species_of[ranks[g]["species"]] += 1
        top = dict(sorted(species_of.items(), key=lambda kv: -kv[1])[:10])
        report["splits"][rank] = {"copies": len(shares), "split": len(split),
                                  "by_truth_species": top}  # fmt: skip
        if rank == "species" and cls_path != "-":
            s = score[has & ~np.isnan(score)]
            w = lengths[has & ~np.isnan(score)]
            order = np.argsort(s)
            cum = np.cumsum(w[order]) / w.sum()
            report["species_score_bp"] = {q: round(float(s[order][np.searchsorted(cum, x)]), 3)
                                          for q, x in (("q25", 0.25), ("median", 0.5),
                                                       ("q75", 0.75))}  # fmt: skip
        print(rank, json.dumps({k: report[k][rank] for k in ("coverage_bp", "consistency_bp")}),
              flush=True)  # fmt: skip
    print(json.dumps({"splits": report["splits"], "score": report.get("species_score_bp")}))
    Path(out).write_text(json.dumps(report, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
