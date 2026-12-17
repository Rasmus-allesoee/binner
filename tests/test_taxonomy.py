"""v0's reference-assisted taxonomy mode (E055): taxa files, species candidates, wiring."""

from __future__ import annotations

import csv
import json

import numpy as np
import pytest
from test_pipeline_v0 import small

from binbench.metrics import evaluate
from binbench.truth import load_truth
from binner.cli import main as binner_main
from binner.pipeline import Config, run
from binner.taxonomy import metabuli_taxa, piece_labels, read_taxa, taxon_candidates, write_taxa

HEADER = (
    "#is_classified\tname\ttaxID\tquery_length\tscore\te_value\trank\tlineage\ttaxID:match_count\n"
)
CUTI = "-_root;d_d__Bacteria;f_f__Propionibacteriaceae;g_g__Cutibacterium;s_s__Cutibacterium acnes"


def test_metabuli_taxa_keeps_prokaryotes_above_the_precision_floors(tmp_path):
    path = tmp_path / "skin_classifications.tsv"
    rows = [
        ("1", "c1", "0.95", "species", CUTI + ";ss_RS_GCF_000008345.1"),  # below species: kept
        ("1", "c2", "0.2", "species", CUTI),  # species below 0.3: genus and family only
        ("1", "c3", "0.05", "species", CUTI),  # below 0.07: nothing
        ("1", "c4", "0.9", "species", "-_root;d_Viruses;s_Cutibacterium phage PA6"),  # a virus
        ("0", "c5", "0", "no rank", "-"),
    ]
    path.write_text(HEADER + "".join(f"{a}\t{b}\t1\t5000\t{s}\t0\t{r}\t{lin}\t1:9 \n"
                                     for a, b, s, r, lin in rows))  # fmt: skip
    taxa = metabuli_taxa(path)
    assert taxa == {
        "c1": {"family": "f__Propionibacteriaceae", "genus": "g__Cutibacterium",
               "species": "s__Cutibacterium acnes"},
        "c2": {"family": "f__Propionibacteriaceae", "genus": "g__Cutibacterium"},
    }  # fmt: skip
    (tmp_path / "old.tsv").write_text(HEADER.replace("\tlineage", ""))
    with pytest.raises(ValueError, match="lineage"):
        metabuli_taxa(tmp_path / "old.tsv")


def test_taxa_file_round_trip_aligns_with_the_contigs(tmp_path):
    path = tmp_path / "taxa.tsv.gz"
    # Rows in another order than the contigs: labels are numbered in contig order.
    write_taxa(path, {"c": {"genus": "g1", "species": "s2"}, "b": {"genus": "g1"},
                      "x": {"species": "s9"}, "d": {"genus": "g2", "species": "s1"}})  # fmt: skip
    assert read_taxa(path, ["a", "b", "c", "d"], "genus").tolist() == [-1, 0, 0, 1]
    assert read_taxa(path, ["a", "b", "c", "d"], "species").tolist() == [-1, -1, 0, 1]
    with pytest.raises(ValueError, match="unknown rank"):
        read_taxa(path, ["a"], "strain")
    (tmp_path / "bad.tsv").write_text("name\tgenus\n")
    with pytest.raises(ValueError, match="contig"):
        read_taxa(tmp_path / "bad.tsv", ["a"], "genus")


def test_taxon_candidates_are_per_sample_and_need_a_marker():
    labels = np.array([0, 0, 1, -1, 0, 1, 1])
    samples = np.array([0, 0, 0, 0, 1, 1, 1])
    has_marker = np.array([False, True, False, True, True, False, True])
    got = taxon_candidates(labels, samples, has_marker)
    # Sample 0 label 1 (contig 2) has no marker gene: no candidate.
    assert [(name, m.tolist()) for name, m in got] == [
        ("T0.0", [0, 1]), ("T1.0", [4]), ("T1.1", [5, 6]),
    ]  # fmt: skip
    assert taxon_candidates(np.full(3, -1), np.zeros(3, int), np.ones(3, bool)) == []
    genus = taxon_candidates(labels, samples, has_marker, "genus")  # E069: genus candidates
    assert [name for name, _ in genus] == ["TG0.0", "TG1.0", "TG1.1"]


def test_piece_labels_take_the_label_with_most_bp():
    labels = np.array([0, 1, 1, -1, 2, -1, 3, 4])
    piece = np.array([0, 0, 0, 0, 1, 2, 3, 3])
    length = np.array([500, 200, 200, 9000, 100, 50, 300, 300])
    # piece 0: label 0 holds 500 bp against label 1's 400 (the unlabelled contig does not
    # count); piece 2 has no label; piece 3 ties, and the lower label wins; piece 4 is empty.
    assert piece_labels(labels, piece, length, 5).tolist() == [0, 2, -1, 3, -1]
    assert piece_labels(np.full(3, -1), np.zeros(3, int), np.ones(3), 1).tolist() == [-1]


def test_taxonomy_candidates_key_is_off_by_default_and_checked():
    assert Config.from_yaml("configs/default.yaml").taxonomy_candidates is False
    default = Config.from_yaml("configs/e053.yaml")  # D032's default, the taxonomy mode's base
    assert default.taxonomy_candidates is False and default.digest() == "60372490793e"
    on = Config(**{**default.__dict__, "taxonomy_candidates": True})
    assert on.digest() != default.digest()
    with pytest.raises(ValueError, match="true or false"):
        small(taxonomy_candidates="yes")
    with pytest.raises(ValueError, match="do not apply"):
        Config(taxonomy_candidates=True)
    # E069: candidate ranks; the default (species) keeps every digest
    assert Config(**{**default.__dict__, "taxonomy_ranks": ["species"]}).digest() == "60372490793e"
    assert Config(**{**on.__dict__, "taxonomy_ranks": ("species", "genus")}).digest() != on.digest()
    for bad in ((), ("species", "species"), ("strain",)):
        with pytest.raises(ValueError, match="taxonomy_ranks"):
            small(taxonomy_ranks=bad)


def _taxa(marker_community, tmp_path, lump: bool = False):
    """A taxa file giving every contig its genome as species (`lump`: one species for all)."""
    with open(marker_community["truth"]) as fh:
        rows = {r["contig_id"]: {"species": "one" if lump else r["genome_id"]}
                for r in csv.DictReader(fh, delimiter="\t")}  # fmt: skip
    path = tmp_path / ("lumped.tsv" if lump else "taxa.tsv")
    write_taxa(path, rows)
    return path


def test_species_candidates_rescue_genomes_the_graph_splits(marker_community, test_panel, tmp_path):
    # Resolution 50 cuts this toy graph into one community per contig: no genome is NC.
    args = (marker_community["contigs"], marker_community["depth"])
    truth = load_truth(marker_community["truth"])
    plain = run(*args, small(leiden_resolutions=(50,)), tmp_path / "plain",
                refs_dir=marker_community["root"])  # fmt: skip
    assert evaluate(plain.binning, truth)["nc"] == 0
    assert "taxonomy" not in plain.stats
    assert json.loads((tmp_path / "plain" / "run.json").read_text())["reference_assisted"] is False

    taxa = _taxa(marker_community, tmp_path)
    out = tmp_path / "taxa"
    config = small(leiden_resolutions=(50,), taxonomy_candidates=True)
    result = run(*args, config, out, refs_dir=marker_community["root"], taxonomy_path=taxa)
    assert evaluate(result.binning, truth)["nc"] == 3
    stats = result.stats["taxonomy"]["species"]
    assert stats["taxa"] == 3 and stats["candidates"] == 3
    assert stats["contigs"] == result.stats["contigs_eligible"]
    record = json.loads((out / "run.json").read_text())
    assert record["reference_assisted"] is True
    assert record["inputs"]["taxonomy"]["path"] == str(taxa)
    pool = np.load(out / "candidates.npz")  # the candidates are part of the saved pool
    assert sum(str(n).startswith("T") for n in pool["extra_names"]) == 3


def test_a_wrong_species_label_costs_little(marker_community, test_panel, tmp_path):
    # One species for all three genomes: its candidate is contaminated, and selection
    # keeps the graph's three NC bins.
    lumped = _taxa(marker_community, tmp_path, lump=True)
    result = run(
        marker_community["contigs"], marker_community["depth"],
        small(taxonomy_candidates=True), tmp_path / "out",
        refs_dir=marker_community["root"], taxonomy_path=lumped,
    )  # fmt: skip
    assert result.stats["taxonomy"]["species"]["candidates"] == 1
    assert evaluate(result.binning, load_truth(marker_community["truth"]))["nc"] == 3


def test_v0_taxonomy_needs_its_file_and_refuses_an_unused_one(
    marker_community, test_panel, tmp_path
):
    taxa = _taxa(marker_community, tmp_path)
    args = (marker_community["contigs"], marker_community["depth"])
    with pytest.raises(ValueError, match="give a taxa file"):
        run(*args, small(taxonomy_candidates=True), tmp_path / "a",
            refs_dir=marker_community["root"])  # fmt: skip
    with pytest.raises(ValueError, match="taxonomy_candidates is off"):
        run(*args, small(), tmp_path / "b", refs_dir=marker_community["root"], taxonomy_path=taxa)


def test_binner_taxa_cli_writes_a_taxa_file(tmp_path, capsys):
    path = tmp_path / "skin_classifications.tsv"
    path.write_text(HEADER + f"1\tc1\t1\t5000\t0.9\t0\tspecies\t{CUTI}\t1:9 \n")
    assert binner_main(["taxa", "--metabuli", str(path), "--out", str(tmp_path / "t.tsv")]) == 0
    assert "1 contigs" in capsys.readouterr().out
    for rank in ("family", "genus", "species"):
        assert read_taxa(tmp_path / "t.tsv", ["c1"], rank).tolist() == [0]
