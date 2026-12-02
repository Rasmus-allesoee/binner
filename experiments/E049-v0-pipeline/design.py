"""E049 design measurements on the three MAM targets (truth used; dev data only).

Run before the scored v0 runs, to fix three settings of `configs/v0.yaml`:
1. Length floor: the NC ceiling on all contigs (the headline universe) when only
   contigs of at least L bp can be binned, for L = 500 to 2,500. Perfect bins
   (every eligible contig of a genome in one bin) are scored with the card
   protocol (200 kb bins). Short contigs left out count against completeness.
2. Depth weight: E044's kNN diagnostic. Every contig of at least 1 kb is a node;
   k = 10 Euclidean neighbours; the mean fraction of a query's neighbours from
   its own genome, by length band, for depth block weights 0.5, 1, 2 and 3
   (log TNF and log(1 + depth), each z-scored and divided by the square root of
   its width, as in E044), plus 4, 6, 10 and depth alone (inf).
3. Grid runtime: seconds and cluster counts of the kNN graph (k = 100) and of
   single Leiden runs on the largest target, Skin s1.

Output: design.json next to this script and Markdown on stdout.
Usage: pixi run python experiments/E049-v0-pipeline/design.py [--part 1 2 3]
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np

from binbench.datasets import load_registry
from binbench.metrics import evaluate
from binbench.truth import load_truth
from binner.cluster import standardize
from binner.features import kmer_frequencies
from binner.graph import LeidenRun, knn, knn_edges, leiden_grid
from binner.io import read_depth, read_fasta

HERE = Path(__file__).resolve().parent
TARGETS = ("cami2-oral-mam-s6", "cami2-gastrointestinal-mam-s0", "cami2-skin-mam-s1")
FLOORS = (500, 750, 1000, 1500, 2000, 2500)
WEIGHTS = (0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0, float("inf"))
BANDS = ((1000, 1500), (1500, 2500), (2500, 5000), (5000, 10000), (10000, 10**12))
MIN_BIN_BP = 200_000


def load(ds_id: str, min_len: int = 1000):
    ds = load_registry()[ds_id]
    truth = load_truth(ds.path("truth"))
    ids, seqs = [], []
    for name, seq in read_fasta(ds.path("contigs")):
        if len(seq) >= min_len:
            ids.append(name)
            seqs.append(seq)
    depth = read_depth(ds.path("depth")).rows(ids)
    return ds, truth, ids, seqs, depth


def features(seqs, depth, weight: float) -> np.ndarray:
    tnf = standardize(np.log(kmer_frequencies(seqs, 4, 1.0)))
    dep = standardize(np.log1p(depth))
    return np.hstack(
        [tnf / np.sqrt(tnf.shape[1]), weight * dep / np.sqrt(dep.shape[1])]
    ).astype(np.float32)


def part1(out: dict) -> None:
    print("\n## 1. NC ceiling on all contigs by length floor (perfect bins)\n")
    print("| Target | " + " | ".join(f"≥ {f:,} bp" for f in FLOORS) + " | no floor |")
    print("| --- |" + " ---: |" * (len(FLOORS) + 1))
    for ds_id in TARGETS:
        ds = load_registry()[ds_id]
        truth = load_truth(ds.path("truth"))
        row = {}
        for floor in (*FLOORS, 0):
            binning = {
                c: g
                for c, g in truth.contig_genome.items()
                if g and truth.contig_length[c] >= floor
            }
            report = evaluate(binning, truth, min_bin_bp=MIN_BIN_BP)
            row[floor] = {"nc": report["nc"], "nc_fragment_required": report["nc_fragment_required"]}
        out.setdefault("ceiling_by_floor", {})[ds_id] = row
        cells = [f"{row[f]['nc']} ({row[f]['nc_fragment_required']})" for f in (*FLOORS, 0)]
        print(f"| {ds_id} | " + " | ".join(cells) + " |")
    print("\nCells: NC (fragment-required NC).")


def part2(out: dict) -> None:
    print("\n## 2. kNN same-genome fraction (k = 10, contigs ≥ 1 kb) by depth weight\n")
    print("| Target | depth weight | " + " | ".join(f"{a}–{b}" for a, b in BANDS) + " | all |")
    print("| --- | ---: |" + " ---: |" * (len(BANDS) + 1))
    for ds_id in TARGETS:
        _, truth, ids, seqs, depth = load(ds_id)
        genome = np.array([truth.contig_genome[c] for c in ids])
        lengths = np.array([len(s) for s in seqs])
        tnf = standardize(np.log(kmer_frequencies(seqs, 4, 1.0)))
        dep = standardize(np.log1p(depth))
        for w in WEIGHTS:
            if np.isinf(w):  # depth only
                x = dep / np.sqrt(dep.shape[1])
            else:
                x = np.hstack([tnf / np.sqrt(tnf.shape[1]), w * dep / np.sqrt(dep.shape[1])])
            idx, _ = knn(x.astype(np.float32), 10, threads=8)
            same = (genome[idx] == genome[:, None]).mean(axis=1)
            cells, row = [], {}
            for lo, hi in BANDS:
                m = (lengths >= lo) & (lengths < hi)
                row[f"{lo}-{hi}"] = float(same[m].mean()) if m.any() else None
                cells.append(f"{same[m].mean():.3f}" if m.any() else "")
            row["all"] = float(same.mean())
            out.setdefault("knn_purity", {}).setdefault(ds_id, {})[str(w)] = row
            print(f"| {ds_id} | {w} | " + " | ".join(cells) + f" | {same.mean():.3f} |")


def part3(out: dict, weight: float) -> None:
    print("\n## 3. Graph and Leiden runtime on Skin s1\n")
    _, truth, ids, seqs, depth = load("cami2-skin-mam-s1")
    lengths = np.array([len(s) for s in seqs])
    x = features(seqs, depth, weight)
    t0 = time.perf_counter()
    idx, d2 = knn(x, 100, threads=8)
    t_knn = time.perf_counter() - t0
    u, v, d = knn_edges(idx, d2)
    res = {"contigs": len(ids), "edges": int(len(u)), "seconds_knn": round(t_knn, 1), "runs": []}
    print(f"{len(ids)} contigs, {len(u)} undirected edges, kNN {t_knn:.1f} s")
    for run in (LeidenRun(100, 1.0, 1), LeidenRun(100, 1.0, 30), LeidenRun(100, 1.0, 110),
                LeidenRun(50, 0.25, 30)):
        t0 = time.perf_counter()
        (labels,) = leiden_grid(len(ids), u, v, d, lengths, [run], seed=0)
        secs = time.perf_counter() - t0
        sizes = np.bincount(labels, weights=lengths)
        n_big = int((sizes >= MIN_BIN_BP).sum())
        res["runs"].append({"run": run.__dict__, "seconds": round(secs, 1),
                            "clusters": int(labels.max() + 1), "clusters_200kb": n_big})
        print(f"{run}: {secs:.1f} s, {labels.max() + 1} clusters, {n_big} of at least 200 kb")
    out["runtime_skin"] = res


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", type=int, nargs="*", default=[1, 2, 3])
    parser.add_argument("--weight", type=float, default=1.0, help="depth weight for part 3")
    args = parser.parse_args()
    path = HERE / "design.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    if 1 in args.part:
        part1(out)
    if 2 in args.part:
        part2(out)
    if 3 in args.part:
        part3(out, args.weight)
    path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
