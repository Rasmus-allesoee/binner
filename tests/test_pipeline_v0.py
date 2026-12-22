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
from binner.pipeline import Config, candidate_pool, load_pool, run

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


def test_v0_grown_pool_runs_and_can_be_rebuilt(marker_community, test_panel, tmp_path):
    # E050's options: groups of long contigs and the size tie-break. On this toy
    # community "long" means at least 5 kb; the community stays fully recovered.
    config = small(long_groups_min_bp=5000, dastool_tie_break="size")
    out = tmp_path / "grown"
    result = run(
        marker_community["contigs"], marker_community["depth"], config, out,
        refs_dir=marker_community["root"],
    )  # fmt: skip
    report = evaluate(result.binning, load_truth(marker_community["truth"]))
    assert report["nc"] == 3
    stats = result.stats
    assert stats["long_groups"] > 0

    npz = np.load(out / "candidates.npz")
    assert npz["has_marker"].sum() == 24  # every marker copy sits on its own contig here
    assert len(npz["extra_offsets"]) == len(npz["extra_names"]) + 1 == stats["long_groups"] + 1
    pool = load_pool(out / "candidates.npz", config.singleton_min_bp)
    assert len(pool) == stats["selection"]["candidates"]
    names = [name for name, _ in pool]
    assert len(names) == len(set(names))
    assert sum(name.startswith("G.") for name in names) == stats["long_groups"]
    lengths = npz["lengths"]
    for name, members in pool:
        if name.startswith("G."):
            assert len(members) >= 2 and (lengths[members] >= 5000).all()
    rows = [r.split("\t") for r in (out / "selection.tsv").read_text().splitlines()[1:]]
    members = dict(pool)
    for row in rows:  # untrimmed bins are their source candidate, contig for contig
        if row[2] == "0":
            assert len(members[row[1]]) == int(row[3])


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


def test_load_pool_follows_the_candidates_file_contract(tmp_path):
    path = tmp_path / "candidates.npz"
    np.savez(
        path,
        labels=np.array([[0, 0, 1, 1]], dtype=np.int32),
        lengths=np.array([100, 300_000, 50, 60]),
        has_marker=np.array([True, False, False, True]),
        extra_names=np.array(["G.0", "G.1"]),
        extra_offsets=np.array([0, 1, 3]),
        extra_members=np.array([0, 1, 3], dtype=np.int32),
    )
    pool = load_pool(path, singleton_min_bp=200_000)
    assert [(name, m.tolist()) for name, m in pool] == [
        ("L0.0", [0, 1]),
        ("L0.1", [2, 3]),
        ("S.1", [1]),
        ("G.0", [0]),
        ("G.1", [1, 3]),
    ]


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


def test_long_groups_are_a_config_key():
    v0 = Config.from_yaml("configs/v0.yaml")
    assert v0.as_dict()["long_groups_min_bp"] == 0  # off: E049's pool
    on = Config(**{**v0.__dict__, "long_groups_min_bp": 100_000})
    assert on.digest() != v0.digest()
    with pytest.raises(ValueError, match="long_groups_min_bp"):
        small(long_groups_min_bp=-1)
    with pytest.raises(ValueError, match="do not apply"):
        Config(long_groups_min_bp=100_000)


def test_keys_added_later_keep_old_digests_at_their_default():
    # E049's runs are logged under this digest; keys added since must not move it.
    v0 = Config.from_yaml("configs/v0.yaml")
    assert v0.digest() == "69243ae8fc1a"
    assert v0.as_dict()["dastool_tie_break"] == "n50"  # run.json still shows every key
    changed = Config(**{**v0.__dict__, "dastool_tie_break": "size"})
    assert changed.digest() != v0.digest()
    assert changed.dastool_params().tie_break == "size"
    with pytest.raises(ValueError, match="tie_break"):
        Config(method="v0", dastool_tie_break="length")
    with pytest.raises(ValueError, match="do not apply"):
        Config(dastool_tie_break="size")  # a v0 key on the floor


def test_tolerant_group_sets_join_the_pool(marker_community, test_panel, tmp_path):
    # E053: one group set per tolerance; 0 keeps E050's strict groups and their names.
    strict = small(long_groups_min_bp=5000, dastool_tie_break="size")
    both = small(long_groups_min_bp=5000, dastool_tie_break="size", long_groups_tolerances=[0, 4])
    run(
        marker_community["contigs"], marker_community["depth"], strict, tmp_path / "strict",
        refs_dir=marker_community["root"],
    )  # fmt: skip
    two = run(
        marker_community["contigs"], marker_community["depth"], both, tmp_path / "both",
        refs_dir=marker_community["root"],
    )  # fmt: skip
    assert evaluate(two.binning, load_truth(marker_community["truth"]))["nc"] == 3
    names = [name for name, _ in load_pool(tmp_path / "both" / "candidates.npz", 5500)]
    strict_names = [name for name, _ in load_pool(tmp_path / "strict" / "candidates.npz", 5500)]
    n_strict = sum(name.startswith("G.") for name in strict_names)
    assert sum(name.startswith("G.") for name in names) == n_strict
    assert sum(name.startswith("G4.") for name in names) > 0
    assert two.stats["long_groups"] == len([n for n in names if n.startswith(("G.", "G4."))])


def test_long_group_tolerances_are_a_config_key():
    # The key's default keeps D030's config and its logged digest; D032 turns it on.
    v0 = Config.from_yaml("configs/e051-sc.yaml")
    assert v0.as_dict()["long_groups_tolerances"] == [0] and v0.digest() == "d45935f0fe6d"
    on = Config(**{**v0.__dict__, "long_groups_tolerances": [0, 4]})
    assert on.long_groups_tolerances == (0, 4) and on.digest() != v0.digest()
    assert on.digest() == Config.from_yaml("configs/e053.yaml").digest()  # D032's default
    for bad in ([], [-1], [0, 0], [1.5], [True]):
        with pytest.raises(ValueError, match="long_groups_tolerances"):
            small(long_groups_tolerances=bad)
    with pytest.raises(ValueError, match="do not apply"):
        Config(long_groups_tolerances=[0, 4])


def test_v0_misfit_tie_break(marker_community, test_panel, tmp_path):
    config = small(dastool_tie_break="misfit")
    result = run(
        marker_community["contigs"], marker_community["depth"], config, tmp_path / "out",
        refs_dir=marker_community["root"],
    )  # fmt: skip
    report = evaluate(result.binning, load_truth(marker_community["truth"]))
    assert report["nc"] == 3
    assert config.digest() != small().digest()


def test_v0_features_file_reproduces_v0_features(marker_community, test_panel, tmp_path):
    # E071: v0's own features written to a file and read back give the same bins.
    from binner.io import read_depth, read_fasta
    from binner.pipeline import v0_features

    config = small()
    ids, seqs = [], []
    for name, seq in read_fasta(marker_community["contigs"]):
        if len(seq) >= config.min_contig_length:
            ids.append(name)
            seqs.append(seq)
    x = v0_features(seqs, read_depth(marker_community["depth"]).rows(ids), config)
    order = np.arange(len(ids))[::-1]  # the file's order need not be the FASTA's
    path = tmp_path / "features.npz"
    np.savez(path, ids=np.array(ids)[order], x=x[order])
    own = run(marker_community["contigs"], marker_community["depth"], config, tmp_path / "a",
              refs_dir=marker_community["root"])  # fmt: skip
    filed = run(
        marker_community["contigs"], marker_community["depth"], small(features="file"),
        tmp_path / "b", refs_dir=marker_community["root"], features_path=path,
    )  # fmt: skip
    assert filed.binning == own.binning
    assert filed.stats["features"] == {"source": "file", "dimensions": x.shape[1], "members": 1}
    record = json.loads((tmp_path / "b" / "run.json").read_text())
    assert record["inputs"]["features"]["path"] == str(path)
    assert small().digest() == small(features="v0").digest()  # the default keeps old digests


def test_v0_features_file_is_checked(marker_community, test_panel, tmp_path):
    path = tmp_path / "f.npz"
    np.savez(path, ids=np.array(["nope"]), x=np.zeros((1, 3)))
    args = (marker_community["contigs"], marker_community["depth"])
    with pytest.raises(ValueError, match="give a features file"):
        run(*args, small(features="file"), tmp_path / "a", refs_dir=marker_community["root"])
    with pytest.raises(ValueError, match="does not set features: file"):
        run(*args, small(), tmp_path / "b", refs_dir=marker_community["root"],
            features_path=path)  # fmt: skip
    with pytest.raises(KeyError, match="no row"):
        run(*args, small(features="file"), tmp_path / "c", refs_dir=marker_community["root"],
            features_path=path)  # fmt: skip
    with pytest.raises(ValueError, match="features must be one of"):
        small(features="tnf")
    pooled = small(features="file", multisplit="split-and-cluster", pooled="joint")
    assert pooled.features == "file"  # the pooled pass's own run uses v0's features (E071)


def test_v0_ensemble_of_identical_members_changes_nothing(marker_community, test_panel, tmp_path):
    # E073: an embedding of two identical members gives the same bins as one, in both modes:
    # concat scales every distance by sqrt(2), and pool holds every candidate twice.
    from binner.io import read_depth, read_fasta
    from binner.pipeline import v0_features

    config = small()
    ids, seqs = [], []
    for name, seq in read_fasta(marker_community["contigs"]):
        if len(seq) >= config.min_contig_length:
            ids.append(name)
            seqs.append(seq)
    x = v0_features(seqs, read_depth(marker_community["depth"]).rows(ids), config)
    one, two = tmp_path / "one.npz", tmp_path / "two.npz"
    np.savez(one, ids=np.array(ids), x=x)
    np.savez(two, ids=np.array(ids), x=np.hstack([x, x]), members=2)
    args = (marker_community["contigs"], marker_community["depth"])
    kw = dict(refs_dir=marker_community["root"])
    base = run(*args, small(features="file"), tmp_path / "a", features_path=one, **kw)
    for mode in ("concat", "pool"):
        out = tmp_path / mode
        result = run(*args, small(features="file", ensemble=mode), out, features_path=two, **kw)
        assert result.binning == base.binning, mode
        assert result.stats["ensemble"] == {"members": 2, "mode": mode,
                                            "graphs": 2 if mode == "pool" else 1}  # fmt: skip
        with np.load(out / "candidates.npz") as npz:
            grid = len(config.leiden_runs())
            assert npz["labels"].shape[0] == (2 * grid if mode == "pool" else grid)
    bad = tmp_path / "bad.npz"
    np.savez(bad, ids=np.array(ids), x=np.hstack([x, x, x[:, :1]]), members=2)  # odd width
    with pytest.raises(ValueError, match="do not split into 2 members"):
        run(*args, small(features="file", ensemble="pool"), tmp_path / "b", features_path=bad,
            **kw)  # fmt: skip
    with pytest.raises(ValueError, match="ensemble must be one of"):
        small(ensemble="vote")
    assert small().digest() == small(ensemble="concat").digest()  # the default keeps digests
