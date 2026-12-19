"""Multi-split binning: candidates never mix samples (E051).

Unit tests for `binner.multisplit`, then method v0 on a two-sample concatenation
whose genomes gA and gB were assembled in both samples and gC in sample S1 only
(tests/synthetic_genes.py).
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from binbench.metrics import evaluate
from binbench.truth import load_truth
from binner.multisplit import (
    pool_by_sample,
    same_sample_edges,
    sample_index,
    stack_labels,
)
from binner.pipeline import Config, load_pool, run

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
SC = dict(multisplit="split-and-cluster")
PAIRS = 5  # gA and gB in S1 and S2, gC in S1


def small(**overrides) -> Config:
    return Config(**{**SMALL_V0, **overrides})


def binned(community, config, out, **kwargs):
    return run(
        community["contigs"], community["depth"], config, out,
        refs_dir=community["root"], **kwargs,
    )  # fmt: skip


def split_report(binning, community):
    return evaluate(binning, load_truth(community["truth"]), split_separator="C")


# --- binner.multisplit ---------------------------------------------------------


def test_sample_index_follows_first_appearance():
    codes, names = sample_index(["S2C1", "S2C2", "S10C1", "S2C3"], "C")
    assert codes.tolist() == [0, 0, 1, 0] and names == ("S2", "S10")
    assert codes.dtype == np.int32
    codes, names = sample_index(["a", "b"], None)  # no separator: one sample
    assert codes.tolist() == [0, 0] and names == ("",)
    with pytest.raises(ValueError, match="separator"):
        sample_index(["S1C1", "contig7"], "C")


def test_stack_labels_keeps_samples_apart_and_the_first_sample_as_is():
    first = (np.array([0, 2]), np.array([[0, 1], [3, 3]], dtype=np.int32))
    second = (np.array([1, 3, 4]), np.array([[0, 0, 1], [0, 0, 0]], dtype=np.int32))
    out = stack_labels([first, second], n_runs=2, n=5)
    assert out.dtype == np.int32
    assert out[:, [0, 2]].tolist() == [[0, 1], [3, 3]]  # first sample unchanged, gaps too
    for r in range(2):
        assert not set(out[r, [0, 2]]) & set(out[r, [1, 3, 4]])
    assert out[0, 1] == out[0, 3] != out[0, 4] and out[1, 1] == out[1, 3] == out[1, 4]


def test_same_sample_edges_drops_edges_between_samples():
    u, v, d = np.array([0, 0, 1]), np.array([1, 2, 2]), np.array([0.1, 0.2, 0.3])
    samples = np.array([0, 0, 1], dtype=np.int32)
    su, sv, sd = same_sample_edges(u, v, d, samples)
    assert su.tolist() == [0] and sv.tolist() == [1] and sd.tolist() == [0.1]


def test_pool_by_sample_groups_candidates_and_refuses_mixed_ones():
    samples = np.array([0, 0, 1, 1], dtype=np.int32)
    pool = [("a", np.array([0, 1])), ("b", np.array([2])), ("c", np.array([1]))]
    parts = pool_by_sample(pool, samples, 2)
    assert [[name for name, _ in part] for part in parts] == [["a", "c"], ["b"]]
    with pytest.raises(ValueError, match="mixes samples"):
        pool_by_sample([("x", np.array([1, 2]))], samples, 2)


# --- the config key --------------------------------------------------------------


def test_multisplit_is_a_config_key_that_keeps_old_digests():
    v0 = Config.from_yaml("configs/v0.yaml")
    assert v0.digest() == "69243ae8fc1a" and v0.as_dict()["multisplit"] == "off"
    assert Config.from_yaml("configs/e050.yaml").digest() == "44806faecb64"
    sc = Config(**{**v0.__dict__, **SC})
    assert sc.digest() != v0.digest()
    with pytest.raises(ValueError, match="multisplit"):
        small(multisplit="both")
    with pytest.raises(ValueError, match="multisplit"):
        small(multisplit="cluster-and-split", leiden_fix_seeds=False)  # deleted in E053
    with pytest.raises(ValueError, match="do not apply"):
        Config(multisplit="split-and-cluster")  # a v0 key on the floor


# --- v0 on a two-sample concatenation ----------------------------------------------


def test_multisplit_bins_every_genome_in_every_sample(
    multisplit_community, multisplit_panel, tmp_path
):
    out = tmp_path / "out"
    result = binned(multisplit_community, small(**SC), out, separator="C")
    for contigs in _bins(result.binning).values():
        assert len({c.split("C", 1)[0] for c in contigs}) == 1  # no bin mixes samples
    report = split_report(result.binning, multisplit_community)
    assert report["nc"] == 3 and report["nc_genome_sample_pairs"] == PAIRS
    assert report["bp_weighted_purity"] > 0.99

    stats = result.stats["multisplit"]
    assert stats["mode"] == "split-and-cluster" and stats["samples"] == ["S1", "S2"]
    assert [s["contigs"] for s in stats["per_sample"]] == [72, 48]
    record = json.loads((out / "run.json").read_text())
    assert record["inputs"]["separator"] == "C"

    npz = np.load(out / "candidates.npz")
    assert npz["sample_names"].tolist() == ["S1", "S2"]
    samples = npz["samples"]
    assert samples.tolist() == [0] * 72 + [1] * 48
    pool = load_pool(out / "candidates.npz", 5500)
    assert len(pool) == result.stats["selection"]["candidates"]
    for _, members in pool:
        assert len(set(samples[members])) == 1


def test_without_multisplit_a_genome_in_two_samples_looks_contaminated(
    multisplit_community, multisplit_panel, tmp_path
):
    # The old behaviour (multisplit off, the default): the whole concatenation is
    # one sample, so gA's and gB's copies cluster together, carry every marker
    # twice, and DAS Tool never selects them. Only gC, assembled once, survives.
    result = binned(multisplit_community, small(), tmp_path / "off", separator="C")
    report = split_report(result.binning, multisplit_community)
    assert report["nc_genome_sample_pairs"] == 1
    assert result.stats["multisplit"]["samples"] == [""]


def test_long_contig_groups_stay_within_one_sample(
    multisplit_community, multisplit_panel, tmp_path
):
    out = tmp_path / "sc"
    config = small(**SC, long_groups_min_bp=5000, long_groups_tolerances=(0, 4))
    result = binned(multisplit_community, config, out, separator="C")
    assert result.stats["long_groups"] > 0
    npz = np.load(out / "candidates.npz")
    groups = [(g, m) for g, m in load_pool(out / "candidates.npz", 5500) if g.startswith("G")]
    assert {g.split(".")[0] for g, _ in groups} == {"G", "G4"}
    for _, members in groups:
        assert len(set(npz["samples"][members])) == 1


def test_one_sample_gives_the_old_pipeline_exactly(marker_community, test_panel, tmp_path):
    # A single-sample input (the MAM targets) bins as before.
    off = binned(marker_community, small(), tmp_path / "off")
    sc = binned(marker_community, small(**SC), tmp_path / "sc", separator="C")
    assert sc.binning == off.binning
    a, b = np.load(tmp_path / "off" / "candidates.npz"), np.load(tmp_path / "sc" / "candidates.npz")
    assert np.array_equal(a["labels"], b["labels"]) and np.array_equal(a["seeds"], b["seeds"])


def test_multisplit_threads_do_not_change_bins(multisplit_community, multisplit_panel, tmp_path):
    one = binned(multisplit_community, small(**SC), tmp_path / "sc1", separator="C", threads=1)
    two = binned(multisplit_community, small(**SC), tmp_path / "sc2", separator="C", threads=2)
    assert one.binning == two.binning


def _bins(binning: dict[str, str]) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for contig, label in binning.items():
        out.setdefault(label, []).append(contig)
    return out


# --- command lines -----------------------------------------------------------------

MULTISPLIT_YAML = (
    "method: v0\nmin_contig_length: 1000\nmarkers: test-panel\nknn_k: 10\n"
    "leiden_percentiles: [100]\nleiden_bandwidths: [0.5, 1.0]\nleiden_resolutions: [0.05, 1.0]\n"
    "singleton_min_bp: 5500\nmin_bin_bp: 0\nmultisplit: split-and-cluster\n"
)


def test_binner_cli_takes_a_separator(multisplit_community, multisplit_panel, tmp_path, capsys):
    from binner.cli import main as binner_main

    cfg = tmp_path / "sc.yaml"
    cfg.write_text(MULTISPLIT_YAML)
    code = binner_main([
        "run", "--contigs", str(multisplit_community["contigs"]),
        "--depth", str(multisplit_community["depth"]), "--config", str(cfg),
        "--out", str(tmp_path / "cli"), "--refs", str(multisplit_community["root"]),
        "--separator", "C",
    ])  # fmt: skip
    assert code == 0
    stats = json.loads(capsys.readouterr().out)
    assert stats["multisplit"]["samples"] == ["S1", "S2"] and stats["bins"] == PAIRS
    assert set(stats["peak_memory_mb"]) == {"markers", "features", "graph", "select"}


def test_binbench_run_passes_the_cards_separator(
    multisplit_community, multisplit_panel, tmp_path, monkeypatch, capsys
):
    import shutil

    from binbench.cli import main as binbench_main

    cards, data = tmp_path / "cards", tmp_path / "data"
    for name in ("cards", "results", "runs"):
        (tmp_path / name).mkdir()
    (cards / "toy-split.yaml").write_text(
        "id: toy-split\ntitle: toy\nrole: dev\nstatus: ready\nkind: simulated\n"
        "source: {}\nhistory: synthetic\n"
        "files: {contigs: contigs.fna, depth: depth.tsv, truth: truth.tsv}\n"
        "protocol: {min_bin_bp: 0, split_separator: C}\n"
    )
    (data / "toy-split").mkdir(parents=True)
    for key in ("contigs", "depth", "truth"):
        shutil.copy(multisplit_community[key], data / "toy-split" / multisplit_community[key].name)
    (data / "refs").mkdir()
    shutil.copy(multisplit_community["panel_path"], data / "refs" / multisplit_panel.filename)
    monkeypatch.setenv("BINNER_DATASETS", str(cards))
    monkeypatch.setenv("BINNER_DATA", str(data))
    monkeypatch.delenv("BINNER_REFS", raising=False)
    monkeypatch.setenv("BINNER_RESULTS", str(tmp_path / "results"))
    monkeypatch.setenv("BINNER_RUNS", str(tmp_path / "runs"))
    cfg = tmp_path / "sc.yaml"
    cfg.write_text(MULTISPLIT_YAML)
    assert binbench_main(["run", "--dataset", "toy-split", "--config", str(cfg)]) == 0
    capsys.readouterr()
    record = json.loads((tmp_path / "results" / "runs.jsonl").read_text().splitlines()[0])
    assert record["binner_stats"]["multisplit"]["samples"] == ["S1", "S2"]
    assert record["metrics"]["nc_genome_sample_pairs"] == PAIRS
    run_json = tmp_path / "runs" / record["run_id"] / "binner" / "run.json"
    assert json.loads(run_json.read_text())["inputs"]["separator"] == "C"


def test_own_depth_columns_match_sample_names_exactly():
    from binner.pipeline import own_depth_columns

    cols = ["D2", "D20", "D2_asm_em", "D20_asm_em"]
    assert [c.tolist() for c in own_depth_columns(cols, ["D2", "D20"])] == [[0, 2], [1, 3]]
    with pytest.raises(ValueError, match="named after sample 'D3'"):
        own_depth_columns(cols, ["D3"])


def test_depth_own_weight_per_sample_graphs(multisplit_community, multisplit_panel, tmp_path):
    # E071: each sample's graph weights its own depth columns apart from the others'.
    plain = binned(multisplit_community, small(**SC), tmp_path / "a", separator="C")
    same = binned(multisplit_community, small(**SC, depth_weight=4.0, depth_own_weight=4.0),
                  tmp_path / "b", separator="C")  # fmt: skip
    assert same.binning == plain.binning  # equal weights: v0 as before
    own = binned(multisplit_community, small(**SC, depth_weight=0.5, depth_own_weight=2.0),
                 tmp_path / "c", separator="C")  # fmt: skip
    report = split_report(own.binning, multisplit_community)
    assert report["nc"] == 3 and report["nc_genome_sample_pairs"] == PAIRS
    assert small().digest() == small(depth_own_weight=0.0).digest()
    with pytest.raises(ValueError, match="depth_own_weight"):
        small(depth_own_weight=-1.0)
    with pytest.raises(ValueError, match="depth_own_weight"):
        small(depth_own_weight=1.0, depth_weight=0.0)
