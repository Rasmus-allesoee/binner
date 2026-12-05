"""E057: the oracle depth table, an upper bound for strain-aware depth (truth; diagnostic only).

Truth is used here only, on dev sites. Nothing in this file feeds `src/binner`.

For one multi-split dev site, from the card's depth table (strobealign --aemb against the
concatenation), its truth and CAMISIM's true abundances (E057's download):
- each genome copy (genome in one sample's assembly) gets its true coverage profile
  C_k x a_g,k, calibrated per depth column as in `ceiling.py` (median measured depth over
  abundance, over copies of >= 100 kb whose species has one genome in the site);
- every eligible contig (>= 1 kb) of a known genome keeps its own deviation from its
  copy's bp-weighted mean depth, while the copy's mean moves to the truth:
  D*_c,k = D_c,k x (C_k a_g,k + eps) / (m_copy,k + eps), with eps = 0.05;
- contigs under 1 kb (v0 never reads them) and contigs of no genome keep their depth.

So the oracle removes cross-mapping between genomes at the copy level and keeps
contig-level noise. Its v0 runs are labelled E057-oracle and are reported apart.

Usage: pixi run python experiments/E057-strain-aware-depth/oracle.py SITE OUT.tsv.gz
Output: the depth table (the card's header and contig order, 6 decimals, gzipped) and a
one-line summary.
"""

from __future__ import annotations

import argparse
import gzip
import importlib.util
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from binbench.datasets import load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.io import read_depth

HERE = Path(__file__).resolve().parent
EPS = 0.05
MIN_CONTIG = 1000

_spec = importlib.util.spec_from_file_location("e057_ceiling", HERE / "ceiling.py")
ceiling = importlib.util.module_from_spec(_spec)
sys.modules["e057_ceiling"] = ceiling
_spec.loader.exec_module(ceiling)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    parser.add_argument("out")
    args = parser.parse_args()
    ds = load_registry()[args.site]
    table = read_depth(ds.path("depth"))
    contigs, samples, depth = table.contigs, list(table.samples), table.values
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(ceiling.d51.SEPARATOR)
    lengths = np.array([truth.contig_length[c] for c in contigs], dtype=float)
    eligible = lengths >= MIN_CONTIG
    keys = np.array([split_truth.contig_genome.get(c, UNKNOWN_GENOME) for c in contigs])
    members: dict[str, list[int]] = defaultdict(list)
    for i in np.flatnonzero(eligible & (keys != UNKNOWN_GENOME)):
        members[keys[i]].append(i)
    ab = ceiling.abundances(args.site, samples)
    species = ceiling.community_species(args.site)
    per_species = defaultdict(set)
    for key in members:
        g = origin[key][1]
        per_species[species.get(g, 0)].add(g)
    mean = {
        key: np.average(depth[m], axis=0, weights=lengths[m]) for key, m in members.items()
    }  # fmt: skip
    calib = [
        (mean[key], ab[origin[key][1]])
        for key, m in members.items()
        if species.get(origin[key][1], 0)
        and len(per_species[species[origin[key][1]]]) == 1
        and origin[key][1] in ab
        and lengths[m].sum() >= ceiling.CALIBRATION_MIN_BP
    ]
    c_k = np.array(
        [np.median([md[k] / a[k] for md, a in calib if a[k] > 0]) for k in range(len(samples))]
    )
    oracle = depth.copy()
    changed = 0
    for key, m in members.items():
        g = origin[key][1]
        true = c_k * ab.get(g, np.zeros(len(samples)))
        oracle[m] = depth[m] * ((true + EPS) / (mean[key] + EPS))
        changed += len(m)
    with gzip.open(args.out, "wt", compresslevel=6) as fh:
        fh.write("contig_id\t" + "\t".join(samples) + "\n")
        for name, row in zip(contigs, oracle, strict=True):
            fh.write(name + "\t" + "\t".join(f"{v:.6f}" for v in row) + "\n")
    print(json.dumps({"site": args.site, "contigs": len(contigs), "changed": changed,
                      "copies": len(members), "calibration_copies": len(calib),
                      "c_k": [round(float(c), 4) for c in c_k]}))  # fmt: skip


if __name__ == "__main__":
    main()
