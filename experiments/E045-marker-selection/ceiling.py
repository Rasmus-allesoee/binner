"""E045 targets, computed with truth before any selection is run.

For each candidate pool (three bin sets) and scored universe it reports:
- the union NC: genomes that at least one of the pool's outputs recovers as NC;
- the truth-assisted ceiling: the most NC genomes that a set of pairwise
  disjoint candidate bins, taken whole as the tools emitted them, can recover.
  It is solved exactly as an integer programme (one bin per genome, no two
  chosen bins sharing a contig). This bounds any whole-bin selector; DAS Tool's
  trimmed sub-bins may in principle pass it slightly.

Inputs: data/dlbinner-oral-pooled/ (truth and bins from E044's prepare.py).
Output: ceiling.json next to this script and Markdown on stdout.
Truth is used here only to set targets; marker_select.py never reads it.

Usage: pixi run python experiments/E045-marker-selection/ceiling.py
"""

from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

from binbench.metrics import evaluate
from binbench.truth import load_truth
from binner.io import read_bins

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DATA = REPO / "data" / "dlbinner-oral-pooled"
MIN_BIN_BP = 200_000
OUTPUTS = {
    "E032": "e032-post.tsv",
    "E040": "e040-taxonomy-post.tsv",
    "SB": "semibin2-native.tsv",
    "SBpre": "semibin2-prerecluster.tsv",
}
POOLS = {"primary": ("E032", "SB", "SBpre"), "secondary": ("E040", "SB", "SBpre")}
UNIVERSES = {"primary": 0, ">=2500 bp": 2500}


def nc_bins(binning: dict[str, str], truth, min_contig_bp: int) -> tuple[list[dict], set, dict]:
    """NC bins of one output, its NC genomes, and the genome classes."""
    report = evaluate(binning, truth, min_bin_bp=MIN_BIN_BP, min_contig_bp=min_contig_bp)
    nc = [
        b
        for b in report["per_bin"]
        if b["majority_genome"] and b["completeness"] > 0.9 and 1 - b["purity"] < 0.05
    ]
    fragment = {g["genome"] for g in report["per_genome"] if g["longest_contig_fraction"] <= 0.9}
    return nc, {b["majority_genome"] for b in nc}, {"fragment_required": fragment}


def ceiling(candidates: list[tuple[str, str, set[str]]]) -> list[int]:
    """Exact maximum set of disjoint bins, at most one per genome (indices)."""
    n = len(candidates)
    rows, cols = [], []
    r = 0
    by_genome = defaultdict(list)
    for i, (_, genome, _) in enumerate(candidates):
        by_genome[genome].append(i)
    for members in by_genome.values():
        if len(members) > 1:
            rows += [r] * len(members)
            cols += members
            r += 1
    by_contig = defaultdict(list)
    for i, (_, _, contigs) in enumerate(candidates):
        for c in contigs:
            by_contig[c].append(i)
    pairs = {tuple(sorted((a, b))) for m in by_contig.values() for a in m for b in m if a < b}
    for a, b in sorted(pairs):
        rows += [r, r]
        cols += [a, b]
        r += 1
    constraints = []
    if r:
        matrix = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, n)).tocsr()
        constraints = [LinearConstraint(matrix, -np.inf, 1)]
    result = milp(
        c=-np.ones(n),
        constraints=constraints,
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
    )
    if not result.success:
        raise RuntimeError(result.message)
    return [i for i in range(n) if result.x[i] > 0.5]


def main() -> None:
    truth = load_truth(DATA / "truth.tsv")
    bins = {k: read_bins(DATA / "bins" / v) for k, v in OUTPUTS.items()}
    out = {}
    for uname, min_contig in UNIVERSES.items():
        per_output = {}
        fragment = set()
        for name, binning in bins.items():
            nc, genomes, classes = nc_bins(binning, truth, min_contig)
            fragment = classes["fragment_required"]
            members = defaultdict(set)
            for contig, label in binning.items():
                members[label].add(contig)
            per_output[name] = (nc, genomes, members)
        for pname, pool in POOLS.items():
            union = set().union(*(per_output[o][1] for o in pool))
            candidates = [
                (f"{o}:{b['bin']}", b["majority_genome"], per_output[o][2][b["bin"]])
                for o in pool
                for b in per_output[o][0]
            ]
            chosen = ceiling(candidates)
            got = {candidates[i][1] for i in chosen}
            from_output = defaultdict(int)
            for i in chosen:
                from_output[candidates[i][0].split(":")[0]] += 1
            best_name = max(pool, key=lambda o: len(per_output[o][1]))
            out[f"{pname} | {uname}"] = {
                "outputs": {o: len(per_output[o][1]) for o in pool},
                "outputs_fragment_required": {o: len(per_output[o][1] & fragment) for o in pool},
                "better_single": best_name,
                "union": len(union),
                "union_fragment_required": len(union & fragment),
                "union_single_capable": len(union - fragment),
                "nc_candidate_bins": len(candidates),
                "ceiling": len(got),
                "ceiling_fragment_required": len(got & fragment),
                "ceiling_single_capable": len(got - fragment),
                "ceiling_bins_from": dict(from_output),
                "ceiling_bins": sorted(candidates[i][0] for i in chosen),
            }
    (HERE / "ceiling.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(
        "| Pool, universe | outputs NC | union (single / fragment) | ceiling (single / fragment) |"
    )
    print("| --- | --- | --- | --- |")
    for key, v in out.items():
        outs = ", ".join(
            f"{o} {n} ({v['outputs_fragment_required'][o]} frag)" for o, n in v["outputs"].items()
        )
        print(
            f"| {key} | {outs} | {v['union']} ({v['union_single_capable']} / "
            f"{v['union_fragment_required']}) | {v['ceiling']} ({v['ceiling_single_capable']} / "
            f"{v['ceiling_fragment_required']}); bins from {v['ceiling_bins_from']} |"
        )


if __name__ == "__main__":
    main()
