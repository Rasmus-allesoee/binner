"""v0's reference-assisted taxonomy mode (E055): taxa files, cuts, propagation, wiring."""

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
from binner.taxonomy import conflicting, metabuli_taxa, propagate, read_taxa, write_taxa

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
    path = tmp_path / "taxa.tsv"
    write_taxa(path, {"b": {"genus": "g1", "species": "s1"}, "c": {"genus": "g1"},
                      "x": {"species": "s9"}})  # fmt: skip
    labels = read_taxa(path, ["a", "b", "c"], ["genus", "species"])
    assert labels["genus"].tolist() == [-1, 0, 0]
    assert labels["species"].tolist() == [-1, 0, -1]
    path.write_text("name\tgenus\n")
    with pytest.raises(ValueError, match="contig"):
        read_taxa(path, ["a"], ["genus"])


def test_conflicting_edges_differ_at_a_rank_both_contigs_carry():
    genus = np.array([0, 0, 1, -1])
    species = np.array([0, 1, -1, -1])
    u, v = np.array([0, 0, 1, 2]), np.array([1, 2, 3, 3])
    # 0-1: same genus, other species -> cut; 0-2: other genus -> cut; 3 has no taxa -> kept
    assert conflicting(u, v, [genus, species]).tolist() == [True, True, False, False]


def test_propagate_needs_three_votes_and_a_majority():
    lab = np.array([-1, 5, 5, 7, -1, 9, -1, 1, 2, 3])
    u = np.array([0, 0, 0, 4, 4, 6, 6, 6, 6])
    v = np.array([1, 2, 3, 5, 1, 7, 8, 9, 1])
    assert propagate(u, v, lab).tolist() == [5, 5, 5, 7, -1, 9, -1, 1, 2, 3]


def test_taxonomy_keys_are_off_by_default_and_checked():
    default = Config.from_yaml("configs/default.yaml")
    assert default.taxonomy_ranks == () and default.digest() == "60372490793e"
    on = Config(**{**default.__dict__, "taxonomy_ranks": ["genus", "species"]})
    assert on.taxonomy_ranks == ("genus", "species") and on.digest() != default.digest()
    for bad in (["strain"], ["species", "species"]):
        with pytest.raises(ValueError, match="taxonomy_ranks"):
            small(taxonomy_ranks=bad)
    with pytest.raises(ValueError, match="taxonomy_min_length"):
        small(taxonomy_ranks=["species"], taxonomy_min_length=-1)
    with pytest.raises(ValueError, match="needs taxonomy_ranks"):
        small(taxonomy_propagate=True)
    with pytest.raises(ValueError, match="do not apply"):
        Config(taxonomy_ranks=["species"])


def _truth_taxa(marker_community, tmp_path):
    """A taxa file that gives every contig its genome as species (a test of the wiring)."""
    with open(marker_community["truth"]) as fh:
        rows = {r["contig_id"]: {"species": r["genome_id"]}
                for r in csv.DictReader(fh, delimiter="\t")}  # fmt: skip
    path = tmp_path / "taxa.tsv"
    write_taxa(path, rows)
    return path


def test_v0_taxonomy_mode_cuts_edges_and_records_its_input(marker_community, test_panel, tmp_path):
    taxa = _truth_taxa(marker_community, tmp_path)
    # k = 40 reaches across genomes on this toy community, so there are edges to cut.
    config = small(knn_k=40, taxonomy_ranks=["species"], taxonomy_min_length=0)
    out = tmp_path / "out"
    result = run(
        marker_community["contigs"], marker_community["depth"], config, out,
        refs_dir=marker_community["root"], taxonomy_path=taxa,
    )  # fmt: skip
    assert evaluate(result.binning, load_truth(marker_community["truth"]))["nc"] == 3
    stats = result.stats["taxonomy"]
    assert stats["ranks"] == ["species"] and stats["edges_cut"] > 0
    assert stats["contigs_with_taxa"]["species"] == result.stats["contigs_eligible"]
    record = json.loads((out / "run.json").read_text())
    assert record["reference_assisted"] is True
    assert record["inputs"]["taxonomy"]["path"] == str(taxa)
    plain = run(
        marker_community["contigs"], marker_community["depth"], small(), tmp_path / "plain",
        refs_dir=marker_community["root"],
    )  # fmt: skip
    assert "taxonomy" not in plain.stats
    assert json.loads((tmp_path / "plain" / "run.json").read_text())["reference_assisted"] is False


def test_v0_taxonomy_needs_its_file_and_refuses_an_unused_one(
    marker_community, test_panel, tmp_path
):
    taxa = _truth_taxa(marker_community, tmp_path)
    args = (marker_community["contigs"], marker_community["depth"])
    with pytest.raises(ValueError, match="give a taxa file"):
        run(*args, small(taxonomy_ranks=["species"]), tmp_path / "a",
            refs_dir=marker_community["root"])  # fmt: skip
    with pytest.raises(ValueError, match="no taxonomy_ranks"):
        run(*args, small(), tmp_path / "b", refs_dir=marker_community["root"], taxonomy_path=taxa)


def test_binner_taxa_cli_writes_a_taxa_file(tmp_path, capsys):
    path = tmp_path / "skin_classifications.tsv"
    path.write_text(HEADER + f"1\tc1\t1\t5000\t0.9\t0\tspecies\t{CUTI}\t1:9 \n")
    assert binner_main(["taxa", "--metabuli", str(path), "--out", str(tmp_path / "t.tsv")]) == 0
    assert "1 contigs" in capsys.readouterr().out
    labels = read_taxa(tmp_path / "t.tsv", ["c1"], ["family", "genus", "species"])
    assert all(lab.tolist() == [0] for lab in labels.values())
