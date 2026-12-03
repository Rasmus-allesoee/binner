"""The marker-gene stage: gene calls, HMM search, filters, cache and checksums.

Synthetic proteins become small HMM profiles and contigs carry their
back-translated genes (tests/synthetic_genes.py), so every rule can be checked
exactly without the real 16 MB panel.
"""

from __future__ import annotations

import numpy as np
import pytest
from synthetic_genes import flank, gene, protein, revcomp, write_panel

from binner import markers
from binner.markers import MarkerTable, Panel, find_markers, install_reference, load_panel


@pytest.fixture(scope="module")
def kit(tmp_path_factory):
    """Three marker proteins (FAM1 with an alias profile FAM1B, FAM2, FAM3) and contigs."""
    rng = np.random.default_rng(11)
    root = tmp_path_factory.mktemp("markers")
    p1, p2, p3 = protein(rng, 320), protein(rng, 280), protein(rng, 300)
    panel = write_panel(
        root / "panel.hmm",
        {"FAM1": p1, "FAM1B": p1, "FAM2": p2, "FAM3": p3},
        aliases={"FAM1B": "FAM1"},
    )
    contigs = {
        # c0: FAM1 forward and FAM2 on the reverse strand
        "c0": flank(rng, 900)
        + gene(rng, p1)
        + flank(rng, 700)
        + revcomp(gene(rng, p2))
        + flank(rng, 900),
        "c1": flank(rng, 3000),  # no gene
        # c2: only the first 40% of FAM3, as a complete short gene
        "c2": flank(rng, 800) + gene(rng, p3[:120]) + flank(rng, 800),
        "c3": flank(rng, 600) + gene(rng, p2) + flank(rng, 600),  # a second FAM2 copy
    }
    return {"root": root, "panel": panel, "contigs": contigs, "proteins": (p1, p2, p3)}


def run(kit, **kwargs) -> tuple[MarkerTable, dict]:
    ids = list(kit["contigs"])
    seqs = [kit["contigs"][c] for c in ids]
    return find_markers(ids, seqs, kit["panel"], kit["root"] / "panel.hmm", **kwargs)


def copies(table: MarkerTable, ids: list[str]) -> set[tuple[str, str]]:
    return {(ids[c], table.families[f]) for c, f in zip(table.contig, table.family, strict=True)}


def test_load_panel_merges_alias_profiles(kit):
    loaded = load_panel(kit["panel"], kit["root"] / "panel.hmm")
    assert loaded.families == ("FAM1", "FAM2", "FAM3")
    assert [loaded.family_of[h.name] for h in loaded.hmms] == [0, 0, 1, 2]


def test_finds_genes_on_both_strands_and_counts_copies(kit):
    table, stats = run(kit)
    ids = list(kit["contigs"])
    assert copies(table, ids) == {("c0", "FAM1"), ("c0", "FAM2"), ("c3", "FAM2")}
    # FAM1 and its alias FAM1B hit the same gene: one family, one copy, not "two families".
    assert stats["genes_multi_family_dropped"] == 0
    counts = table.counts(len(ids)).toarray()
    assert counts.tolist() == [[1, 1, 0], [0, 0, 0], [0, 0, 0], [0, 1, 0]]


def test_hmm_coverage_filter(kit):
    ids = list(kit["contigs"])
    strict, stats = run(kit)
    assert ("c2", "FAM3") not in copies(strict, ids)
    assert stats["hits_low_coverage_dropped"] >= 1
    lenient, _ = run(kit, min_hmm_coverage=0.3)
    assert ("c2", "FAM3") in copies(lenient, ids)


def test_gene_hitting_two_families_is_dropped(tmp_path, kit):
    p1, p2, _ = kit["proteins"]
    panel = write_panel(tmp_path / "twin.hmm", {"FAM1": p1, "TWIN": p1, "FAM2": p2})
    ids = ["c0"]
    table, stats = find_markers(ids, [kit["contigs"]["c0"]], panel, tmp_path / "twin.hmm")
    assert copies(table, ids) == {("c0", "FAM2")}
    assert stats["genes_multi_family_dropped"] == 1


def test_checksum_mismatch_is_refused(kit, tmp_path):
    bad = Panel("test", "panel.hmm", "0" * 64, 3, kit["panel"].aliases)
    with pytest.raises(ValueError, match="SHA-256"):
        load_panel(bad, kit["root"] / "panel.hmm")


def test_family_count_must_match_the_panel(kit):
    wrong = Panel("test", "panel.hmm", kit["panel"].sha256, 107, kit["panel"].aliases)
    with pytest.raises(ValueError, match="families"):
        load_panel(wrong, kit["root"] / "panel.hmm")


def test_cache_is_reused_and_keyed_by_content(kit, tmp_path, monkeypatch):
    first, stats = run(kit, cache_dir=tmp_path)
    assert stats["cache"] == "written"
    assert len(list(tmp_path.glob("markers-*.tsv"))) == 1

    def boom(*args, **kwargs):
        raise AssertionError("gene calling ran although the cache should be used")

    monkeypatch.setattr(markers, "_call_genes", boom)
    again, stats = run(kit, cache_dir=tmp_path)
    assert stats["cache"] == "hit"
    assert np.array_equal(again.contig, first.contig)
    assert np.array_equal(again.family, first.family)
    assert again.families == first.families
    # A different contig set (or a different filter) is a different key.
    with pytest.raises(AssertionError, match="gene calling ran"):
        run(kit, cache_dir=tmp_path, min_hmm_coverage=0.3)


def test_threads_give_the_same_table(kit):
    one, _ = run(kit, threads=1)
    two, _ = run(kit, threads=2)
    assert np.array_equal(one.contig, two.contig) and np.array_equal(one.family, two.family)


def test_seed_contigs_use_the_median_family():
    # Contigs carrying each family: F0 on 1 contig, F1 on 3, F2 on 2. Sorted counts
    # [1, 2, 3]; the median is 2, so F2's contigs are the seeds (SemiBin2's rule).
    table = MarkerTable(
        families=("F0", "F1", "F2"),
        family_hmm_length=np.array([100, 200, 300]),
        contig=np.array([0, 1, 2, 3, 4, 5]),
        family=np.array([0, 1, 1, 1, 2, 2]),
    )
    assert table.seed_contigs().tolist() == [4, 5]
    # Ties in count go to the shortest HMM, as in SemiBin2.
    tie = MarkerTable(
        families=("F0", "F1"),
        family_hmm_length=np.array([300, 100]),
        contig=np.array([0, 1, 2, 3]),
        family=np.array([0, 0, 1, 1]),
    )
    assert tie.seed_contigs().tolist() == [2, 3]
    empty = MarkerTable(("F0",), np.array([10]), np.array([], int), np.array([], int))
    assert empty.seed_contigs().tolist() == []


def test_seed_contigs_within_a_sample_use_its_own_median():
    # Whole table: F0 on 2 contigs, F1 on 3, F2 on 2; the median count 2 ties F0 and
    # F2, and F0 has the shorter HMM. Within contigs {1, 2, 4, 5, 6} (one sample of a
    # concatenation) the counts are 1, 2, 2, so F1 (shorter than F2) gives the seeds.
    table = MarkerTable(
        families=("F0", "F1", "F2"),
        family_hmm_length=np.array([100, 200, 300]),
        contig=np.array([0, 1, 2, 3, 4, 5, 6]),
        family=np.array([0, 1, 1, 1, 2, 2, 0]),
    )
    assert table.seed_contigs().tolist() == [0, 6]
    assert table.seed_contigs(within=np.arange(7)).tolist() == [0, 6]
    assert table.seed_contigs(within=np.array([1, 2, 4, 5, 6])).tolist() == [1, 2]
    assert table.seed_contigs(within=np.array([3])).tolist() == [3]
    assert table.seed_contigs(within=np.array([], dtype=int)).tolist() == []


def test_reference_path_comes_from_refs_dir(tmp_path, monkeypatch):
    panel = markers.PANELS["semibin2-107"]
    assert markers.reference_path(panel, tmp_path) == tmp_path / "semibin2-marker.hmm"
    monkeypatch.setenv("BINNER_REFS", str(tmp_path / "env"))
    assert markers.reference_path(panel) == tmp_path / "env" / "semibin2-marker.hmm"
    monkeypatch.delenv("BINNER_REFS")
    with pytest.raises(FileNotFoundError, match="BINNER_REFS"):
        markers.reference_path(panel)


def test_install_reference_checks_the_checksum(kit, tmp_path):
    source = kit["root"] / "panel.hmm"
    dest = install_reference(kit["panel"], source, tmp_path / "refs")
    assert dest == tmp_path / "refs" / kit["panel"].filename
    assert dest.read_bytes() == source.read_bytes()
    assert not list((tmp_path / "refs").glob("*.partial"))
    other = tmp_path / "other.hmm"
    other.write_bytes(source.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="SHA-256"):
        install_reference(kit["panel"], other, tmp_path / "refs2")
    assert not (tmp_path / "refs2").exists()
