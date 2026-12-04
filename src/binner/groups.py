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
- the length floor `min_bp` for a long contig;
- the tolerance `max_duplicated` (E053).

Method: single linkage over the graph's edges between two long contigs, in
order of increasing distance (ties by contig index). A single-copy marker
family carried by two contigs of a group suggests two genomes, so families act
as cannot-links: a join is refused if the merged group would have more than
`max_duplicated` families carried by two or more of its contigs. The count is
over the whole merged group, so tolerance cannot pile up join after join. At
0 (E050) two groups join only if they share no family; real genomes carry a
few duplicated "single-copy" markers, and E051 found that this strict rule
blocks 70 of 100 lost long-contig genome-sample pairs. Contigs without markers
join freely along edges. Only contigs that the graph already calls neighbours
can ever join, which keeps far-apart partial genomes from adding up to a
complete-looking chimera.

Output: every union formed, in the order formed, as a candidate named
`<prefix>.<i>`. Groups are added to the pool; selection keeps whichever version
of a genome scores best. E050 recovers 10 of E049's 16 long-contig genomes this
way.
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
    max_duplicated: int = 0,
    prefix: str = "G",
) -> list[tuple[str, np.ndarray]]:
    """Unions of long contigs formed by cannot-linked single linkage over kNN edges."""
    if max_duplicated < 0:
        raise ValueError("max_duplicated must be >= 0")
    lengths = np.asarray(lengths)
    long = lengths >= min_bp
    u, v, d = np.asarray(u), np.asarray(v), np.asarray(d)
    keep = long[u] & long[v]
    a, b, d = np.minimum(u, v)[keep], np.maximum(u, v)[keep], d[keep]
    order = np.lexsort((b, a, d))
    counts = sparse.csr_matrix(counts)
    root: dict[int, int] = {}
    families: dict[int, dict[int, int]] = {}  # family -> contigs of the group carrying it
    duplicated: dict[int, int] = {}  # families carried by two or more contigs
    members: dict[int, list[int]] = {}

    def find(i: int) -> int:
        if i not in root:
            root[i] = i
            found = counts.indices[counts.indptr[i] : counts.indptr[i + 1]].tolist()
            families[i] = dict.fromkeys(found, 1)
            duplicated[i] = 0
            members[i] = [i]
            return i
        while root[i] != i:
            root[i] = root[root[i]]
            i = root[i]
        return i

    groups: list[tuple[str, np.ndarray]] = []
    for t in order:
        x, y = find(int(a[t])), find(int(b[t]))
        if x == y:
            continue
        small, big = sorted((families[x], families[y]), key=len)
        both = new = 0  # families duplicated in both groups; families first duplicated here
        for family, count in small.items():
            other = big.get(family, 0)
            both += count >= 2 and other >= 2
            new += count == 1 and other == 1
        merged = duplicated[x] + duplicated[y] - both + new
        if merged > max_duplicated:
            continue
        x, y = min(x, y), max(x, y)
        root[y] = x
        for family, count in families.pop(y).items():
            families[x][family] = families[x].get(family, 0) + count
        duplicated[x] = merged
        del duplicated[y]
        members[x] += members.pop(y)
        groups.append((f"{prefix}.{len(groups)}", np.array(sorted(members[x]), dtype=np.int64)))
    return groups
