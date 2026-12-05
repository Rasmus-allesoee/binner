"""E057 step 3: what a depth table does to twins and to everything else, before v0 runs.

Truth is used here only, on dev sites. Nothing in this file feeds `src/binner`.

For one multi-split dev site and several depth tables (the card's, and E057's variants),
on v0's eligible contigs (>= 1 kb, from E053's run):
- twin ratio: for E054's missed twin pairs (`twins-<site>.json`), the distance between
  the two copies' bp-weighted centres in the depth block (log1p, z-scored), divided by
  the missed copy's bp-weighted spread there, as `ceiling.py` measures it; reported as
  the pairs at >= 2 and >= 1, and the median;
- no-harm check (E044's kNN diagnostic): in v0's own features (z-scored log TNF and
  log1p depth, block-scaled, depth weight 4), each contig's 10 nearest neighbours within
  its sample; the share of them from the contig's own genome, averaged over contigs of a
  known genome, overall and for the twins' copies.

Usage: python depth_diagnostics.py SITE NAME=DEPTH.tsv[.gz] [NAME=DEPTH ...] [--threads N]
Output: depth-diagnostics-<site>.json in the current folder, and a summary on stdout.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np

from binbench.datasets import load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.cluster import standardize
from binner.features import kmer_frequencies
from binner.graph import knn
from binner.io import read_depth, read_fasta
from binner.pipeline import Config

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
K = 10

_spec = importlib.util.spec_from_file_location(
    "e051_diagnostics", ROOT / "experiments" / "E051-multisplit" / "diagnostics.py"
)
d51 = importlib.util.module_from_spec(_spec)
sys.modules["e051_diagnostics"] = d51
_spec.loader.exec_module(d51)


def centre_spread(x: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, float]:
    centre = np.average(x, axis=0, weights=w)
    return centre, float(np.average(np.linalg.norm(x - centre, axis=1), weights=w))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    parser.add_argument("depths", nargs="+", help="NAME=PATH")
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    ds = load_registry()[args.site]
    run = d51.Run(d51.latest(args.site, "E053"))
    ids, lengths, samples = run.ids, run.lengths.astype(float), run.samples
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    keys = np.array([split_truth.contig_genome.get(c, UNKNOWN_GENOME) for c in ids])
    known = keys != UNKNOWN_GENOME
    members: dict[tuple, np.ndarray] = {}
    for key, p in origin.items():
        m = np.flatnonzero(keys == key)
        if len(m):
            members[p] = m
    with open(ROOT / "experiments" / "E054-taxonomy-headroom" / f"twins-{args.site}.json") as fh:
        twins = [r for r in json.load(fh)["pairs"] if r["twin_like"]]
    pairs = [
        (tuple(r["pair"]), (r["pair"][0], r["partner"]))
        for r in twins
        if tuple(r["pair"]) in members and (r["pair"][0], r["partner"]) in members
    ]
    twin_contigs = np.zeros(len(ids), dtype=bool)
    for p, q in pairs:
        twin_contigs[members[p]] = True
        twin_contigs[members[q]] = True

    t0 = time.perf_counter()
    index = {c: i for i, c in enumerate(ids)}
    seqs = [""] * len(ids)
    for name, seq in read_fasta(ds.path("contigs")):
        i = index.get(name)
        if i is not None:
            seqs[i] = seq
    config = Config.from_yaml(ROOT / "configs" / "default.yaml")
    tnf = standardize(np.log(kmer_frequencies(seqs, config.kmer_k, config.kmer_pseudocount)))
    del seqs
    tnf_block = tnf / np.sqrt(tnf.shape[1])
    out: dict = {"site": args.site, "run": run.record["run_id"], "twin_pairs": len(pairs),
                 "features_seconds": round(time.perf_counter() - t0)}  # fmt: skip

    for spec in args.depths:
        name, path = spec.split("=", 1)
        t0 = time.perf_counter()
        dep = standardize(np.log1p(read_depth(path).rows(ids)))
        ratios = []
        for p, q in pairs:
            cp, sp = centre_spread(dep[members[p]], lengths[members[p]])
            cq, _ = centre_spread(dep[members[q]], lengths[members[q]])
            ratios.append(float(np.linalg.norm(cp - cq) / sp))
        x = np.hstack([tnf_block, config.depth_weight * dep / np.sqrt(dep.shape[1])])
        same = np.full(len(ids), np.nan)
        for s in np.unique(samples):
            idx = np.flatnonzero(samples == s)
            if len(idx) <= K:
                continue
            nbr, _ = knn(x[idx], K, threads=args.threads)
            kk = keys[idx]
            same[idx] = (kk[nbr] == kk[:, None]).mean(axis=1)
        ratios_arr = np.array(ratios)
        out[name] = {
            "path": path,
            "twin_ratio_ge_2": int((ratios_arr >= 2).sum()),
            "twin_ratio_ge_1": int((ratios_arr >= 1).sum()),
            "twin_ratio_median": round(float(np.median(ratios_arr)), 3) if ratios else None,
            "knn_same_genome": round(float(np.nanmean(same[known])), 4),
            "knn_same_genome_twin_copies": round(float(np.nanmean(same[known & twin_contigs])), 4),
            "seconds": round(time.perf_counter() - t0),
            "twin_ratios": [round(r, 3) for r in ratios],
        }
        print(name, {k: v for k, v in out[name].items() if k != "twin_ratios"}, flush=True)
    Path(f"depth-diagnostics-{args.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
