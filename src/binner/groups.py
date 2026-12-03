"""Groups of long contigs as candidate bins: kNN single linkage with marker cannot-links.

Purpose: a genome made of a few long contigs (hundreds of kb to Mbp) needs its
contigs together in one candidate, and v0's Leiden runs never give that. Their
RBER model, with contig length as node size, charges resolution x density x
size_i x size_j for joining two nodes; for two Mbp contigs that is far above any
edge weight (E049: 17-160 against at most 1). These groups are made without
that penalty.

Inputs:
- contig lengths (bp);
- marker copy counts per contig (contigs x families, from `binner.markers`);
- the kNN graph's undirected edges (u, v) and their squared feature distances d
  (`binner.graph.knn_edges`);
- the length floor `min_bp` for a long contig.

Method: single linkage over the graph's edges between two long contigs, in
order of increasing distance (ties by contig index). Two groups join only if
they share no marker family: a single-copy family seen twice means two genomes,
so marker families are cannot-links. Contigs without markers join freely along
edges. Only contigs that the graph already calls neighbours can ever join,
which keeps far-apart partial genomes from adding up to a complete-looking
chimera.

Output: every union formed, in the order formed, as a candidate named
`G.<i>`. Groups are added to the pool; selection keeps whichever version of a
genome scores best. E050 recovers 10 of E049's 16 long-contig genomes this way.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse


def long_contig_groups(
    lengths: np.ndarray,
    counts: sparse.csr_matrix,
    u: np.ndarray,
    v: np.ndarray,
    d: np.ndarray,
    min_bp: int,
) -> list[tuple[str, np.ndarray]]:
    """Unions of long contigs formed by cannot-linked single linkage over kNN edges."""
    lengths = np.asarray(lengths)
    long = lengths >= min_bp
    u, v, d = np.asarray(u), np.asarray(v), np.asarray(d)
    keep = long[u] & long[v]
    a, b, d = np.minimum(u, v)[keep], np.maximum(u, v)[keep], d[keep]
    order = np.lexsort((b, a, d))
    counts = sparse.csr_matrix(counts)
    root: dict[int, int] = {}
    families: dict[int, set[int]] = {}
    members: dict[int, list[int]] = {}

    def find(i: int) -> int:
        if i not in root:
            root[i] = i
            families[i] = set(counts.indices[counts.indptr[i] : counts.indptr[i + 1]].tolist())
            members[i] = [i]
            return i
        while root[i] != i:
            root[i] = root[root[i]]
            i = root[i]
        return i

    groups: list[tuple[str, np.ndarray]] = []
    for t in order:
        x, y = find(int(a[t])), find(int(b[t]))
        if x == y or families[x] & families[y]:
            continue
        x, y = min(x, y), max(x, y)
        root[y] = x
        families[x] |= families.pop(y)
        members[x] += members.pop(y)
        groups.append((f"G.{len(groups)}", np.array(sorted(members[x]), dtype=np.int64)))
    return groups
