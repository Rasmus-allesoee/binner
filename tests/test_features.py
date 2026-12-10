import numpy as np
import pytest

from binner.features import abundance_features, canonical_index, kmer_counts, kmer_frequencies


def revcomp(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def test_canonical_k4_has_136_classes():
    lookup, n = canonical_index(4)
    assert n == 136
    assert lookup.shape == (256,)


def test_counts_are_strand_symmetric():
    seq = "ACGTTGCAAGGCTTACCGATNNACGTAGCTAGGCT"
    assert np.array_equal(kmer_counts(seq), kmer_counts(revcomp(seq)))


def test_windows_with_n_are_skipped():
    # "ACGTNACGT": only the two 4-mers without N are valid, both "ACGT".
    counts = kmer_counts("ACGTNACGT")
    assert counts.sum() == 2


def test_short_sequence_gives_zero_counts():
    assert kmer_counts("ACG").sum() == 0


def test_frequencies_rows_sum_to_one():
    freqs = kmer_frequencies(["ACGTACGTAAAA", "GGGGCCCCAT"], pseudocount=1.0)
    assert freqs.shape == (2, 136)
    assert np.allclose(freqs.sum(axis=1), 1.0, atol=1e-5)
    assert (freqs > 0).all()


def test_abundance_transforms():
    depth = np.array([[0.0, 3.0], [1.0, 1.0]])
    assert np.allclose(abundance_features(depth, "log1p"), np.log1p(depth))
    assert np.allclose(abundance_features(depth, "relative").sum(axis=0), 1.0)
    with pytest.raises(ValueError):
        abundance_features(depth, "bogus")


def test_kmer_count_matrix_equals_row_by_row_counts():
    import numpy as np

    from binner.features import kmer_count_matrix, kmer_counts

    rng = np.random.default_rng(1)
    seqs = ["".join(rng.choice(list("ACGTN"), size=int(n), p=[0.24, 0.24, 0.24, 0.24, 0.04]))
            for n in rng.integers(0, 700, size=60)] + ["ACG", "", "ACGTACGT"]  # fmt: skip
    for k in (3, 4, 5):
        expected = np.array([kmer_counts(s, k) for s in seqs])
        assert np.array_equal(kmer_count_matrix(seqs, k, chunk_bp=2000), expected)
        assert np.array_equal(kmer_count_matrix(seqs, k), expected)
