"""Per-contig feature extraction (composition and abundance)."""

from binner.features.abundance import abundance_features
from binner.features.composition import (
    canonical_index,
    kmer_count_matrix,
    kmer_counts,
    kmer_frequencies,
)

__all__ = [
    "abundance_features",
    "canonical_index",
    "kmer_count_matrix",
    "kmer_counts",
    "kmer_frequencies",
]
