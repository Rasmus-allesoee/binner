"""Method v0 end to end: markers, kNN graph, Leiden grid, candidate pool, DAS Tool.

Runs on a small synthetic community whose three genomes each carry one copy of
every family of an 8-family test panel (tests/synthetic_genes.py).
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from binbench.metrics import evaluate
from binbench.truth import load_truth
from binner.cli import main as binner_main
from binner.io import read_bins
from binner.pipeline import Config, candidate_pool, run

# All edges kept: on this toy graph every such run gives one cluster per genome.
# (With half the edges, a 19-contig part of one genome ties the whole genome on
# marker score and wins DAS Tool's N50 tie-break, which is DAS Tool's behaviour.)
SMALL_V0 = dict(
    method="v0",
    min_contig_length=1000,
    markers="test-panel",
    knn_k=10,
    leiden_percentiles=(100,),
    leiden_bandwidths=(0.5, 1.0),
    leiden_resolutions=(0.05, 1.0),
    singleton_min_bp=5500,
    min_bin_bp=0,
)


def small(**overrides) -> Config:
    return Config(**{**SMALL_V0, **overrides})


def test_v0_recovers_the_marker_community(marker_community, test_panel, tmp_path):
    config = small()
    out = tmp_path / "out"
    result = run(
        marker_community["contigs"], marker_community["depth"], config, out,
        refs_dir=marker_community["root"],
    )  # fmt: skip
    report = evaluate(result.binning, load_truth(marker_community["truth"]))
    assert report["nc"] == 3
    assert report["bp_weighted_purity"] > 0.99

    stats = result.stats
    assert stats["markers"]["copies"] == 24  # 3 genomes x 8 families
    assert stats["seeds"] == 3  # one median-family contig per genome
    assert stats["leiden_runs"] == 4 and len(stats["clusters_per_run"]) == 4
    assert stats["selection"]["selected"] == 3 and stats["bins"] == 3

    # The written files follow their contracts.
    assert read_bins(out / "bins.tsv") == result.binning
    record = json.loads((out / "run.json").read_text())
    assert record["config"]["method"] == "v0" and record["config_digest"] == config.digest()
    pool = np.load(out / "candidates.npz")
    assert pool["labels"].shape == (4, stats["contigs_eligible"])
    assert pool["runs"].tolist()[0] == [100.0, 0.5, 0.05]
    assert len(pool["ids"]) == len(pool["lengths"]) == stats["contigs_eligible"]
    assert len(pool["seeds"]) == 3
    rows = (out / "selection.tsv").read_text().splitlines()
    assert rows[0].split("\t")[:3] == ["bin_id", "source", "trimmed"]
    assert len(rows) == 4
    for row in rows[1:]:
        fields = row.split("\t")
        assert float(fields[6]) == 100.0 and float(fields[7]) == 0.0  # completeness, contam.


def test_v0_threads_and_cache_do_not_change_bins(marker_community, test_panel, tmp_path):
    config = small()
    one = run(
        marker_community["contigs"], marker_community["depth"], config, tmp_path / "a",
        refs_dir=marker_community["root"], cache_dir=tmp_path / "cache", threads=1,
    )  # fmt: skip
    two = run(
        marker_community["contigs"], marker_community["depth"], config, tmp_path / "b",
        refs_dir=marker_community["root"], cache_dir=tmp_path / "cache", threads=2,
    )  # fmt: skip
    assert one.stats["markers"]["cache"] == "written"
    assert two.stats["markers"]["cache"] == "hit"
    assert one.binning == two.binning
    a = np.load(tmp_path / "a" / "candidates.npz")
    b = np.load(tmp_path / "b" / "candidates.npz")
    assert np.array_equal(a["labels"], b["labels"])


def test_v0_needs_depth_and_its_reference(marker_community, test_panel, tmp_path):
    with pytest.raises(ValueError, match="depth"):
        run(marker_community["contigs"], None, small(), tmp_path / "x",
            refs_dir=marker_community["root"])  # fmt: skip
    with pytest.raises(FileNotFoundError, match="binbench refs"):
        run(marker_community["contigs"], marker_community["depth"], small(), tmp_path / "y",
            refs_dir=tmp_path)  # fmt: skip
    with pytest.raises(ValueError, match="unknown marker panel"):
        run(marker_community["contigs"], marker_community["depth"],
            small(markers="no-such-panel"), tmp_path / "z")  # fmt: skip


def test_binner_cli_runs_v0(marker_community, test_panel, tmp_path, capsys):
    cfg = tmp_path / "v0.yaml"
    cfg.write_text(
        "method: v0\nmin_contig_length: 1000\nmarkers: test-panel\nknn_k: 10\n"
        "leiden_percentiles: [100]\nleiden_bandwidths: [1.0]\nleiden_resolutions: [0.05]\n"
        "min_bin_bp: 0\n"
    )
    code = binner_main([
        "run", "--contigs", str(marker_community["contigs"]),
        "--depth", str(marker_community["depth"]), "--config", str(cfg),
        "--out", str(tmp_path / "cli"), "--refs", str(marker_community["root"]),
        "--cache", str(tmp_path / "cache"), "--threads", "2",
    ])  # fmt: skip
    assert code == 0
    stats = json.loads(capsys.readouterr().out)
    assert stats["bins"] == 3 and stats["threads"] == 2


def test_candidate_pool_keeps_marked_clusters_and_long_contigs():
    labels = np.array([[0, 0, 1, 1, 2], [0, 1, 1, 1, 1]], dtype=np.int32)
    has_marker = np.array([False, False, True, False, False])
    lengths = np.array([100, 300_000, 50, 60, 250_000])
    pool = candidate_pool(labels, has_marker, lengths, singleton_min_bp=200_000)
    assert [(name, members.tolist()) for name, members in pool] == [
        ("L0.1", [2, 3]),  # run 0: only cluster 1 carries a marker
        ("L1.1", [1, 2, 3, 4]),
        ("S.1", [1]),  # long contigs, marked or not
        ("S.4", [4]),
    ]


def test_candidate_pool_handles_gaps_in_labels():
    # Fixed seed nodes keep their own labels, so labels need not be contiguous.
    labels = np.array([[7, 7, 3, 3]], dtype=np.int32)
    pool = candidate_pool(labels, np.array([True, False, False, True]), np.ones(4, int), 10)
    assert [(name, m.tolist()) for name, m in pool] == [("L0.3", [2, 3]), ("L0.7", [0, 1])]


def test_config_keys_belong_to_their_method(tmp_path):
    cfg = tmp_path / "c.yaml"
    cfg.write_text("method: v0\nmin_cluster_size: 5\n")
    with pytest.raises(ValueError, match="do not apply to method 'v0'"):
        Config.from_yaml(cfg)
    cfg.write_text("method: baseline-hdbscan\nknn_k: 5\n")
    with pytest.raises(ValueError, match="do not apply"):
        Config.from_yaml(cfg)
    with pytest.raises(ValueError, match="do not apply"):
        Config(method="v0", abundance_weight=2.0)
    cfg.write_text("method: v0\nleiden_resolutions: []\n")
    with pytest.raises(ValueError, match="Leiden grid"):
        Config.from_yaml(cfg)
    with pytest.raises(ValueError):
        Config(method="v0", leiden_percentiles=(0,))
    with pytest.raises(ValueError):
        Config(method="v0", dastool_score_threshold=2.0)


def test_config_digest_covers_only_the_method_keys():
    # The floor's digest is how the run log names its config; it must never drift.
    floor = Config.from_yaml("configs/baseline-hdbscan.yaml")
    assert floor.digest() == "515f93a1889e"
    assert set(floor.as_dict()) == {
        "method", "min_contig_length", "kmer_k", "kmer_pseudocount", "min_bin_bp",
        "abundance_transform", "abundance_weight", "min_cluster_size",
    }  # fmt: skip
    assert Config.from_yaml("configs/default.yaml").method in ("baseline-hdbscan", "v0")
    v0 = Config.from_yaml("configs/v0.yaml")
    assert len(v0.leiden_runs()) == 96
    assert v0.as_dict()["leiden_resolutions"] == [1, 5, 10, 30, 50, 70, 90, 110]
    assert v0.digest() != small().digest()
