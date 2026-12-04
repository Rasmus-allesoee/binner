"""E053 diagnostic: which of E051's lost long-contig pairs the tolerant groups bring back.

Truth is used here, on dev sites only, after the runs. Nothing in this file
feeds `src/binner`.

E051 classed every reachable (sample, genome) copy that no candidate of the SC
pool recovers as NC. A *long-contig* loss is a copy that no candidate covers
above 90% and whose eligible contigs have a median length >= 100 kb (Oral 21,
Gastrointestinal 51, Skin 28); for 13, 43 and 14 of them, two long contigs
share a marker family, so E050's strict groups refuse to join them.

For one multi-split dev site this script:
1. reproduces E051's long-contig losses and its shared-family count from the
   SC run (`E051-sc`);
2. builds the t = 4 tolerant groups (the chosen variant, `offline.py`) from
   the cached long-long edges, and asks which lost pairs some tolerant group
   now recovers as NC (in the pool) and which DAS Tool selects (t4-added);
3. classes the pairs still lost: the copy's long contigs are not connected
   by same-sample kNN edges between long contigs, or they are connected but
   carry more than 4 duplicated families, or neither (a join order or a
   chimera blocks them).

Usage: pixi run python experiments/E053-pool-upgrade/lostpairs.py SITE
Output: lostpairs-<site>.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from binbench.datasets import load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.groups import long_contig_groups

HERE = Path(__file__).resolve().parent


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


offline = _load("e053_offline", HERE / "offline.py")
d51 = offline.d51
TOLERANCE = 4
EXPECTED = {  # E051's lost long-contig pairs, and those whose long contigs share a family
    "cami2-oral": (21, 13),
    "cami2-gastrointestinal": (51, 43),
    "cami2-skin": (28, 14),
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    args = parser.parse_args()
    ds = load_registry()[args.site]
    min_bin_bp = ds.protocol["min_bin_bp"]
    sc = d51.Run(d51.latest(args.site, "E051-sc"))
    counts = d51.marker_counts(sc)
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    min_bp = sc.config.long_groups_min_bp

    # 1. E051's long-contig losses.
    pool = sc.pool()
    nc, best = d51.candidate_table(sc, pool, split_truth, origin, min_bin_bp)
    pool_pairs = {p for _, p, _ in nc}
    reach = d51.reachable_pairs(sc, split_truth, origin, min_bin_bp)
    lost = {
        p
        for p, median in reach.items()
        if p not in pool_pairs
        and best[p]["cover"] <= d51.NC_COMPLETENESS
        and median >= d51.LONG_MEDIAN
    }
    members_of = defaultdict(list)
    for i, c in enumerate(sc.ids):
        key = split_truth.contig_genome.get(c, UNKNOWN_GENOME)
        if key != UNKNOWN_GENOME:
            members_of[origin[key]].append(i)
    long_of = {p: [i for i in members_of[p] if sc.lengths[i] >= min_bp] for p in lost}

    def duplicated(contigs: list[int]) -> int:
        seen = Counter()
        for i in contigs:
            seen.update(counts[i].indices.tolist())
        return sum(c >= 2 for c in seen.values())

    shared = {p for p in lost if duplicated(long_of[p]) > 0}
    expected = EXPECTED[args.site]
    if (len(lost), len(shared)) != expected:
        found = (len(lost), len(shared))
        raise SystemExit(f"{args.site}: lost and shared {found}; E051 had {expected}")
    print(f"{args.site}: reproduces E051's {len(lost)} lost long-contig pairs, "
          f"{len(shared)} sharing a family", flush=True)  # fmt: skip

    # 2. The tolerant groups: in the pool, and selected.
    u, v, d = offline.long_edges(ds, sc, threads=8)
    groups = long_contig_groups(
        sc.lengths, counts, u, v, d, min_bp, max_duplicated=TOLERANCE, prefix=f"G{TOLERANCE}"
    )
    nc_groups, _ = d51.candidate_table(sc, groups, split_truth, origin, min_bin_bp)
    in_pool = lost & {p for _, p, _ in nc_groups}
    _, selected_pairs = offline.scored(sc, pool + groups, counts, truth, ds.protocol)
    selected = in_pool & selected_pairs

    # 3. Why the rest stay lost.
    n = len(sc.ids)
    graph = sparse.coo_matrix((np.ones(len(u)), (u, v)), shape=(n, n)).tocsr()
    reasons = Counter()
    for p in lost - in_pool:
        contigs = np.array(long_of[p])
        if len(contigs) < 2:
            reasons["one long contig, not enough alone"] += 1
            continue
        sub = graph[contigs][:, contigs]
        parts, _ = connected_components(sub, directed=False)
        if parts > 1:
            reasons["long contigs not kNN-connected"] += 1
        elif duplicated(long_of[p]) > TOLERANCE:
            reasons[f"more than {TOLERANCE} duplicated families"] += 1
        else:
            reasons["connected and tolerated, joined elsewhere first"] += 1
    out = {
        "lost_long_contig_pairs": len(lost),
        "sharing_a_family": len(shared),
        "tolerance": TOLERANCE,
        "in_pool": len(in_pool),
        "in_pool_sharing_a_family": len(in_pool & shared),
        "selected": len(selected),
        "still_lost": dict(sorted(reasons.items())),
    }
    print(json.dumps(out, indent=1), flush=True)
    (HERE / f"lostpairs-{args.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
