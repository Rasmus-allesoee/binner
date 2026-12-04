"""Long-contig groups: single linkage over kNN edges between long contigs, marker cannot-links
(strict, E050, or tolerating a few duplicated families, E053)."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import sparse

from binner.groups import long_contig_groups

N_FAM = 6


def counts_matrix(rows: list[list[int]]) -> sparse.csr_matrix:
    r = [i for i, fams in enumerate(rows) for _ in fams]
    c = [f for fams in rows for f in fams]
    return sparse.csr_matrix((np.ones(len(r), dtype=np.int32), (r, c)), shape=(len(rows), N_FAM))


def edges(*triples):
    u, v, d = zip(*triples, strict=True)
    return np.array(u), np.array(v), np.array(d, dtype=np.float64)


def as_lists(groups):
    return [(name, members.tolist()) for name, members in groups]


def test_each_genome_joins_and_shared_families_block_the_rest():
    # Genome A: contigs 0 and 1; genome B: contigs 2 and 3. Each genome carries
    # families 0-3 once, so A and B share families and never join.
    counts = counts_matrix([[0, 1], [2, 3], [0, 1], [2, 3]])
    lengths = np.full(4, 500_000)
    u, v, d = edges((0, 1, 1.0), (2, 3, 2.0), (1, 2, 3.0), (0, 3, 4.0))
    groups = long_contig_groups(lengths, counts, u, v, d, min_bp=100_000)
    assert as_lists(groups) == [("G.0", [0, 1]), ("G.1", [2, 3])]


def test_merges_follow_distance_and_every_union_is_a_candidate():
    # 0-1 join first, then 2 joins them; 3 shares family 0 with 0, so it stays out.
    counts = counts_matrix([[0], [1], [2], [0]])
    lengths = np.full(4, 200_000)
    u, v, d = edges((1, 2, 5.0), (0, 1, 1.0), (2, 3, 6.0), (0, 3, 0.5))
    groups = long_contig_groups(lengths, counts, u, v, d, min_bp=100_000)
    # Pair (0, 3) is closest but shares family 0; (0, 1) then (1, 2) join.
    assert as_lists(groups) == [("G.0", [0, 1]), ("G.1", [0, 1, 2])]


def test_short_contigs_and_their_edges_are_ignored():
    counts = counts_matrix([[0], [1], [2]])
    lengths = np.array([300_000, 300_000, 50_000])
    u, v, d = edges((0, 2, 0.1), (1, 2, 0.2), (0, 1, 1.0))
    groups = long_contig_groups(lengths, counts, u, v, d, min_bp=100_000)
    assert as_lists(groups) == [("G.0", [0, 1])]


def test_only_graph_edges_can_join():
    # 0 and 1 would be compatible, but no kNN edge links them.
    counts = counts_matrix([[0], [1], [0]])
    lengths = np.full(3, 150_000)
    u, v, d = edges((0, 2, 1.0))
    assert long_contig_groups(lengths, counts, u, v, d, min_bp=100_000) == []


def test_marker_free_contigs_join_freely_and_ties_break_by_index():
    counts = counts_matrix([[0, 1, 2], [], [3, 4, 5], []])
    lengths = np.full(4, 120_000)
    u, v, d = edges((2, 3, 1.0), (0, 1, 1.0), (1, 2, 2.0))
    groups = long_contig_groups(lengths, counts, u, v, d, min_bp=100_000)
    assert as_lists(groups) == [("G.0", [0, 1]), ("G.1", [2, 3]), ("G.2", [0, 1, 2, 3])]


def test_no_long_contigs_means_no_groups():
    counts = counts_matrix([[0], [1]])
    u, v, d = edges((0, 1, 1.0))
    assert long_contig_groups(np.array([1000, 2000]), counts, u, v, d, min_bp=100_000) == []


def test_a_tolerance_lets_genomes_with_a_duplicated_marker_join():
    # One genome: contig 1 carries family 0 again (a real duplicated marker).
    counts = counts_matrix([[0, 1, 2], [0, 3]])
    lengths = np.full(2, 400_000)
    u, v, d = edges((0, 1, 1.0))
    assert long_contig_groups(lengths, counts, u, v, d, min_bp=100_000) == []
    groups = long_contig_groups(lengths, counts, u, v, d, min_bp=100_000, max_duplicated=1)
    assert as_lists(groups) == [("G.0", [0, 1])]


def test_the_tolerance_counts_the_whole_merged_group():
    # Each join alone adds one duplicated family; together they would make two.
    counts = counts_matrix([[0, 1], [0, 2], [1, 3]])
    lengths = np.full(3, 300_000)
    u, v, d = edges((0, 1, 1.0), (1, 2, 2.0))
    one = long_contig_groups(lengths, counts, u, v, d, min_bp=100_000, max_duplicated=1)
    assert as_lists(one) == [("G.0", [0, 1])]
    two = long_contig_groups(lengths, counts, u, v, d, min_bp=100_000, max_duplicated=2)
    assert as_lists(two) == [("G.0", [0, 1]), ("G.1", [0, 1, 2])]


def test_a_family_already_duplicated_in_both_groups_counts_once():
    # Groups {0, 1} and {2, 3} each carry family 0 twice; joining them keeps one
    # duplicated family (0) and adds none.
    counts = counts_matrix([[0, 1], [0, 2], [0, 3], [0, 4]])
    lengths = np.full(4, 300_000)
    u, v, d = edges((0, 1, 1.0), (2, 3, 1.5), (1, 2, 2.0))
    groups = long_contig_groups(lengths, counts, u, v, d, min_bp=100_000, max_duplicated=1)
    assert as_lists(groups) == [("G.0", [0, 1]), ("G.1", [2, 3]), ("G.2", [0, 1, 2, 3])]


def test_tolerant_groups_take_their_own_prefix_and_reject_negative_tolerances():
    counts = counts_matrix([[0], [1]])
    u, v, d = edges((0, 1, 1.0))
    lengths = np.full(2, 200_000)
    groups = long_contig_groups(lengths, counts, u, v, d, 100_000, max_duplicated=4, prefix="G4")
    assert as_lists(groups) == [("G4.0", [0, 1])]
    with pytest.raises(ValueError, match="max_duplicated"):
        long_contig_groups(lengths, counts, u, v, d, 100_000, max_duplicated=-1)
