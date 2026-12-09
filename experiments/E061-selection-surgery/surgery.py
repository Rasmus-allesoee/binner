"""E061: truth-free candidate surgery (the note's C1, C3, C4), as functions on one candidate.

No truth here: every function sees only a candidate's contigs, their marker genes,
lengths and v0's features. The diagnosis and the offline variants call them.

- `semibin_split` (C1): SemiBin2 2.6.1's `recluster_bins` rule. k is the upper median of
  the per-family contig counts (families present only); the contigs carrying the family
  at that count with the shortest HMM are the seeds (`MarkerTable.seed_contigs`, the
  product's own copy of the rule). If k > 1, length-weighted k-means with those seeds as
  the initial centres splits the candidate into k parts.
- `purify` (C3): first drop the contigs carrying a duplicated family that lie farthest
  from the bp-weighted centre of the remaining contigs, one at a time, until marker
  contamination is <= 5%; then drop marker-free contigs farther from the centre than
  the 99th percentile of the distances of the remaining contigs that carry a family
  present once (the trusted core). Each step that changes something gives a candidate.
- `drop_short_redundant` (C4): CompleteBin's rule. In a candidate with 5-10% marker
  contamination, drop the contigs under 2.5 kb that carry a duplicated family.
- `recursive_leiden` (C2): for a candidate with more than 4 duplicated families (E053's
  tolerance), RBER Leiden (the pipeline's: node sizes are contig lengths, edge weights
  exp(-d / scale), the sample graph's median distance as scale) on the candidate's
  induced kNN subgraph, at the pipeline's resolutions in rising order. Each
  resolution's parts of at least `min_bp` become candidates; it stops at the first
  resolution where no such part duplicates more than 4 families. RBER's resolution is
  relative to the graph's density, so on a candidate's subgraph it adapts to the local
  density, unlike the global grid.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse
from sklearn.cluster import KMeans

NC_CONTAMINATION = 5.0
SHORT_BP = 2500


def semibin_split(table, x: np.ndarray, lengths: np.ndarray, members: np.ndarray) -> list:
    """C1: the candidate's parts (arrays of contig indices), or [] if k <= 1."""
    seeds = table.seed_contigs(within=members)
    if len(seeds) <= 1:
        return []
    feats = x[members].astype(np.float64)
    pos = {c: i for i, c in enumerate(members.tolist())}
    init = feats[[pos[int(s)] for s in seeds]]
    if len(np.unique(init, axis=0)) < len(init):
        init = init + np.arange(len(init))[:, None] * 1e-9  # identical seeds: separate them
    km = KMeans(n_clusters=len(seeds), init=init, n_init=1, random_state=0)
    labels = km.fit(feats, sample_weight=lengths[members].astype(np.float64)).labels_
    return [members[labels == k] for k in range(len(seeds)) if (labels == k).any()]


def _contamination(fam: np.ndarray, n_families: int) -> float:
    """CheckM-style marker contamination (%) of a families x contigs count matrix."""
    per_family = np.asarray(fam.sum(axis=1)).ravel()
    present = per_family > 0
    return 100.0 * (per_family[present] - 1).sum() / n_families


def purify(counts: sparse.csr_matrix, x: np.ndarray, lengths: np.ndarray,
           members: np.ndarray) -> list:  # fmt: skip
    """C3: up to two purified versions of a candidate (see the module docstring)."""
    n_families = counts.shape[1]
    keep = np.ones(len(members), dtype=bool)
    sub = counts[members].T.tocsr()  # families x contigs of this candidate
    has = np.asarray(sub.sum(axis=0)).ravel() > 0
    feats = x[members].astype(np.float64)
    w = lengths[members].astype(np.float64)
    out = []

    def distances() -> np.ndarray:
        centre = np.average(feats[keep], axis=0, weights=w[keep])
        return np.linalg.norm(feats - centre, axis=1)

    # Step 1: duplicated-marker contigs, farthest first, until contamination <= 5%.
    changed = False
    while True:
        fam = sub[:, keep]
        if _contamination(fam, n_families) <= NC_CONTAMINATION:
            break
        per_family = np.asarray(fam.sum(axis=1)).ravel()
        dup_families = per_family > 1
        carriers = keep & (np.asarray(sub[dup_families].sum(axis=0)).ravel() > 0)
        if not carriers.any() or keep.sum() <= 1:
            break
        d = distances()
        d[~carriers] = -1.0
        keep[int(np.argmax(d))] = False
        changed = True
    if changed and keep.any():
        out.append(members[keep])
    # Step 2: marker-free contigs beyond the trusted core's 99th-percentile distance.
    fam = sub[:, keep]
    per_family = np.asarray(fam.sum(axis=1)).ravel()
    single = per_family == 1
    core = keep & (np.asarray(sub[single].sum(axis=0)).ravel() > 0)
    if core.sum() >= 5:
        d = distances()
        limit = np.percentile(d[core], 99)
        drop = keep & ~has & (d > limit)
        if drop.any():
            keep &= ~drop
            out.append(members[keep])
    return out


def drop_short_redundant(counts: sparse.csr_matrix, lengths: np.ndarray,
                         members: np.ndarray) -> list:  # fmt: skip
    """C4: [the candidate without its short duplicated-family contigs], or []."""
    sub = counts[members].T.tocsr()
    contamination = _contamination(sub, counts.shape[1])
    if not 5.0 < contamination <= 10.0:
        return []
    per_family = np.asarray(sub.sum(axis=1)).ravel()
    carriers = np.asarray(sub[per_family > 1].sum(axis=0)).ravel() > 0
    drop = carriers & (lengths[members] < SHORT_BP)
    if not drop.any() or drop.all():
        return []
    return [members[~drop]]


TOLERANCE = 4
RESOLUTIONS = (1.0, 5.0, 10.0, 30.0, 50.0, 70.0, 90.0, 110.0)


def duplicated_families(counts: sparse.csr_matrix, members: np.ndarray) -> int:
    per_family = np.asarray(counts[members].sum(axis=0)).ravel()
    return int((per_family > 1).sum())


def recursive_leiden(counts: sparse.csr_matrix, adjacency: sparse.csr_matrix, scale: float,
                     lengths: np.ndarray, members: np.ndarray, min_bp: int) -> list:  # fmt: skip
    """C2: parts of a candidate from Leiden on its induced subgraph (module docstring)."""
    import igraph
    import leidenalg

    if duplicated_families(counts, members) <= TOLERANCE:
        return []
    sub = adjacency[members][:, members].tocoo()
    keep = sub.row < sub.col
    if not keep.any():
        return []
    graph = igraph.Graph(n=len(members), directed=False)
    graph.add_edges(np.column_stack([sub.row[keep], sub.col[keep]]).astype(np.int64))
    weights = np.exp(-sub.data[keep] / scale).tolist()
    sizes = [int(s) for s in lengths[members]]
    out = []
    for resolution in RESOLUTIONS:
        partition = leidenalg.RBERVertexPartition(
            graph, weights=weights, node_sizes=sizes, resolution_parameter=resolution
        )
        optimiser = leidenalg.Optimiser()
        optimiser.consider_comms = leidenalg.ALL_NEIGH_COMMS
        optimiser.refine_consider_comms = leidenalg.ALL_NEIGH_COMMS
        optimiser.set_rng_seed(0)
        optimiser.optimise_partition(partition, n_iterations=-1)
        labels = np.asarray(partition.membership)
        parts = [members[labels == k] for k in np.unique(labels)]
        parts = [p for p in parts if lengths[p].sum() >= min_bp and len(p) < len(members)]
        out.extend(parts)
        if all(duplicated_families(counts, p) <= TOLERANCE for p in parts):
            break
    return out
