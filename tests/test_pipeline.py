"""End to end: bin the synthetic community and score it."""

import json

import pytest

from binbench.metrics import evaluate
from binbench.truth import load_truth
from binner.cli import main as binner_main
from binner.io import read_bins, read_depth, read_fasta, write_bins
from binner.pipeline import Config, run

SMALL = Config(min_cluster_size=5, min_bin_bp=0)


def test_io_round_trip(community, tmp_path):
    records = list(read_fasta(community["contigs"]))
    assert len(records) == 120 and records[0][0] == "S1C1"
    depth = read_depth(community["depth"])
    assert depth.values.shape == (120, 3)
    write_bins(tmp_path / "b.tsv", {"x": "bin_1", "y": "bin_2"})
    assert read_bins(tmp_path / "b.tsv") == {"x": "bin_1", "y": "bin_2"}


def test_fasta_rejects_duplicates(tmp_path):
    bad = tmp_path / "dup.fna"
    bad.write_text(">a\nACGT\n>a\nACGT\n")
    with pytest.raises(ValueError, match="duplicate"):
        list(read_fasta(bad))


def test_config_rejects_unknown_keys(tmp_path):
    cfg = tmp_path / "c.yaml"
    cfg.write_text("method: baseline-hdbscan\nmin_contig_lenght: 10\n")
    with pytest.raises(ValueError, match="unknown config keys"):
        Config.from_yaml(cfg)


def test_baseline_recovers_the_easy_community(community, tmp_path):
    result = run(community["contigs"], community["depth"], SMALL, tmp_path / "out")
    assert (tmp_path / "out" / "bins.tsv").exists()
    record = json.loads((tmp_path / "out" / "run.json").read_text())
    assert record["config_digest"] == SMALL.digest()
    report = evaluate(result.binning, load_truth(community["truth"]))
    assert report["nc"] >= 2
    assert report["bp_weighted_purity"] > 0.95


def test_binner_cli(community, tmp_path, capsys):
    cfg = tmp_path / "c.yaml"
    cfg.write_text("min_cluster_size: 5\nmin_bin_bp: 0\n")
    code = binner_main(
        [
            "run",
            "--contigs",
            str(community["contigs"]),
            "--depth",
            str(community["depth"]),
            "--config",
            str(cfg),
            "--out",
            str(tmp_path / "cli"),
        ]
    )
    assert code == 0
    assert json.loads(capsys.readouterr().out)["bins"] >= 2
