"""DAS Tool selection over a candidate pool, scored by marker counts."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import sparse

from binner.select import DasToolParams, dastool, dastool_score, quality

N_FAM = 10


def counts_matrix(rows: list[list[int]]) -> sparse.csr_matrix:
    """Contig x family copy counts from a list of per-contig family lists."""
    data, r, c = [], [], []
    for i, fams in enumerate(rows):
        for f in fams:
            data.append(1)
            r.append(i)
            c.append(f)
    return sparse.csr_matrix((data, (r, c)), shape=(len(rows), N_FAM), dtype=np.int32)


def test_quality_and_score_follow_das_tool():
    q = quality(np.array([1, 1, 2, 3, 0, 0, 0, 0, 0, 1]), N_FAM)
    assert (q.unique, q.duplicated, q.extra) == (5, 2, 3)
    assert q.completeness == pytest.approx(50.0) and q.contamination == pytest.approx(30.0)
    p = DasToolParams()
    assert dastool_score(q, p) == pytest.approx(5 / 10 - 0.6 * 2 / 5 - 0.5 * 3 / 10)


def test_picks_the_cleaner_bin_and_trims_the_other():
    # Contigs 0 and 1 carry all ten families once; contig 2 duplicates three of them.
    counts = counts_matrix([[0, 1, 2, 3, 4], [5, 6, 7, 8, 9], [0, 1, 2]])
    lengths = np.array([500_000, 400_000, 300_000])
    pool = [("clean", np.array([0, 1])), ("merged", np.array([0, 1, 2]))]
    selected, stats = dastool(pool, counts, lengths)
    # "merged" scores 1 - 0.6 * 3/10 - 0.5 * 3/10 = 0.67, "clean" 1.0. After "clean"
    # is taken, "merged" is trimmed to contig 2 (score 0.3), which is not emitted.
    assert [s.name for s in selected] == ["clean"]
    assert selected[0].contigs.tolist() == [0, 1]
    assert selected[0].score == pytest.approx(1.0)
    assert stats["candidates_scored"] == 2
    assert stats["picks_below_threshold"] == 1


def test_a_trimmed_bin_can_be_selected():
    # Genome X: contigs 1 and 2 (all families). Genome Y: contig 0 (all families).
    # Candidate "xy" = X plus Y's contig is contaminated; "y" is clean and wins first,
    # then "xy" is trimmed to X and selected.
    counts = counts_matrix([list(range(10)), [0, 1, 2, 3, 4], [5, 6, 7, 8, 9]])
    lengths = np.array([2_000_000, 1_000_000, 900_000])
    pool = [("y", np.array([0])), ("xy", np.array([0, 1, 2]))]
    selected, _ = dastool(pool, counts, lengths)
    assert [(s.name, s.contigs.tolist(), s.trimmed) for s in selected] == [
        ("y", [0], False),
        ("xy", [1, 2], True),
    ]


def test_bins_without_markers_or_below_threshold_are_not_selected():
    counts = counts_matrix([[0, 1, 2, 3], [], [0, 1, 2, 3, 4, 5, 6]])
    lengths = np.array([300_000, 300_000, 800_000])
    pool = [("weak", np.array([0])), ("empty", np.array([1])), ("ok", np.array([2]))]
    selected, stats = dastool(pool, counts, lengths)
    assert [s.name for s in selected] == ["ok"]  # 0.7 >= 0.5; "weak" scores 0.4
    assert stats["candidates_scored"] == 2  # "empty" carries no marker


def test_ties_break_by_n50_then_size_then_name():
    counts = counts_matrix([list(range(10)), list(range(10)), list(range(10))])
    lengths = np.array([1_000_000, 1_000_000, 2_000_000])
    pool = [("b", np.array([0])), ("a", np.array([1])), ("long", np.array([2]))]
    selected, _ = dastool(pool, counts, lengths)
    assert [s.name for s in selected] == ["long", "a", "b"]


def test_size_tie_break_keeps_marker_free_contigs():
    # Genome: contigs 0 and 1 carry all ten families; contigs 2-4 are short and
    # marker-free. "part" ties "whole" on marker score and has the higher N50.
    counts = counts_matrix([[0, 1, 2, 3, 4], [5, 6, 7, 8, 9], [], [], []])
    lengths = np.array([500_000, 400_000, 100_000, 100_000, 100_000])
    pool = [("whole", np.arange(5)), ("part", np.array([0, 1]))]  # N50 400 kb and 500 kb
    by_n50, _ = dastool(pool, counts, lengths)
    assert [s.name for s in by_n50] == ["part"]  # DAS Tool's rule: score, N50, size
    by_size, _ = dastool(pool, counts, lengths, DasToolParams(tie_break="size"))
    assert [(s.name, s.size) for s in by_size] == [("whole", 1_200_000)]
    # Only exact score ties are affected: a cleaner part still wins on score.
    counts = counts_matrix([[0, 1, 2, 3, 4], [5, 6, 7, 8, 9], [0], [], []])
    by_size, _ = dastool(pool, counts, lengths, DasToolParams(tie_break="size"))
    assert [s.name for s in by_size] == ["part"]


def test_duplicate_candidates_are_merged_before_selection():
    counts = counts_matrix([list(range(10)), []])
    lengths = np.array([1_000_000, 50_000])
    pool = [("first", np.array([0, 1])), ("same", np.array([1, 0])), ("solo", np.array([0]))]
    selected, stats = dastool(pool, counts, lengths)
    assert stats["candidates_distinct"] == 2
    # Same score and N50 as "solo", but larger: "first" wins and "solo" is emptied.
    assert [s.name for s in selected] == ["first"]


def test_params_validate():
    with pytest.raises(ValueError):
        DasToolParams(score_threshold=1.5)
    with pytest.raises(ValueError, match="tie_break"):
        DasToolParams(tie_break="length")


def test_misfit_breaks_exact_score_ties():
    import numpy as np
    from scipy import sparse

    from binner.select import DasToolParams, Misfit, dastool

    # Genome A: contigs 0-3 (marker on 0), well connected; contig 4 belongs with 5 (B).
    # X = A complete; Y = A without contig 3 but with foreign contig 4 (larger). Both
    # carry the same single marker: an exact score tie.
    lengths = np.array([1000, 1000, 1000, 500, 900, 1000])
    counts = sparse.csr_matrix((np.ones(1, dtype=np.int32), ([0], [0])), shape=(6, 1))
    u = np.array([0, 0, 0, 1, 1, 2, 4])
    v = np.array([1, 2, 3, 2, 3, 3, 5])
    d = np.full(len(u), 1.0)
    misfit = Misfit(u, v, d, np.ones(6), lengths)
    x, y = np.array([0, 1, 2, 3]), np.array([0, 1, 2, 4])
    assert misfit(x) == 0.0 and misfit(y) > 0.0
    pool = [("Y", y), ("X", x)]
    by_size, _ = dastool(
        pool, counts, lengths, DasToolParams(score_threshold=0.5, tie_break="size")
    )
    assert by_size[0].name == "Y"  # larger wins on size
    params = DasToolParams(score_threshold=0.5, tie_break="misfit")
    by_misfit, _ = dastool(pool, counts, lengths, params, tie=misfit)
    assert by_misfit[0].name == "X"
    import pytest

    with pytest.raises(ValueError):
        dastool(pool, counts, lengths, DasToolParams(tie_break="misfit"))
