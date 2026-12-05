"""The binbench CLI end to end, against a temporary registry, data root and run log."""

import json
import shutil

import pytest

from binbench.cli import main as binbench_main
from binbench.runlog import SealedDatasetError


@pytest.fixture
def workspace(community, tmp_path, monkeypatch):
    cards, data = tmp_path / "cards", tmp_path / "data"
    for name in ("cards", "results", "runs"):
        (tmp_path / name).mkdir()
    for role in ("dev", "test"):
        ds_id = f"toy-{role}"
        (cards / f"{ds_id}.yaml").write_text(
            f"id: {ds_id}\ntitle: toy\nrole: {role}\nstatus: ready\nkind: simulated\n"
            "source: {}\nhistory: synthetic\n"
            "files: {contigs: contigs.fna, depth: depth.tsv, truth: truth.tsv}\n"
            "protocol: {min_bin_bp: 0, split_separator: C, secondary_min_contig_bp: 4000}\n"
        )
        (data / ds_id).mkdir(parents=True)
        for key in ("contigs", "depth", "truth"):
            shutil.copy(community[key], data / ds_id / community[key].name)
    monkeypatch.setenv("BINNER_DATASETS", str(cards))
    monkeypatch.setenv("BINNER_DATA", str(data))
    monkeypatch.setenv("BINNER_RESULTS", str(tmp_path / "results"))
    monkeypatch.setenv("BINNER_RUNS", str(tmp_path / "runs"))
    config = tmp_path / "small.yaml"
    config.write_text("min_cluster_size: 5\nmin_bin_bp: 0\n")
    return tmp_path, config


def runs(tmp_path):
    lines = (tmp_path / "results" / "runs.jsonl").read_text().splitlines()
    return [json.loads(line) for line in lines]


def test_run_eval_and_table(workspace, capsys):
    tmp_path, config = workspace
    assert (
        binbench_main(["run", "--dataset", "toy-dev", "--config", str(config), "--label", "a"]) == 0
    )
    first = runs(tmp_path)[0]
    assert first["label"] == "a" and first["metrics"]["nc"] >= 2
    assert first["config"]["digest"] and "commit" in first["git"]
    # Both universes in one record: all contigs, and the card's secondary floor.
    assert first["metrics"]["protocol"]["min_contig_bp"] == 0
    assert first["metrics_secondary"]["protocol"]["min_contig_bp"] == 4000
    assert first["metrics"]["nc_genome_sample_pairs"] == first["metrics"]["nc"]  # one sample
    assert (tmp_path / "runs" / first["run_id"] / "metrics_secondary.json").exists()
    bins = tmp_path / "runs" / first["run_id"] / "binner" / "bins.tsv"
    assert binbench_main(["eval", "--dataset", "toy-dev", "--bins", str(bins), "--label", "b"]) == 0
    assert [r["label"] for r in runs(tmp_path)] == ["a", "b"]
    assert (tmp_path / "runs" / first["run_id"] / "metrics.json").exists()
    assert (
        binbench_main(
            ["eval", "--dataset", "toy-dev", "--bins", str(bins), "--min-contig-bp", "4000"]
        )
        == 0
    )
    assert runs(tmp_path)[-1]["metrics"]["protocol"]["min_contig_bp"] == 4000
    assert runs(tmp_path)[-1]["metrics"]["genomes_total"] == 3
    assert runs(tmp_path)[-1]["metrics_secondary"] is None  # same floor as the headline
    capsys.readouterr()
    assert binbench_main(["table"]) == 0
    out = capsys.readouterr().out
    assert "toy-dev" in out and "NC frag" in out and "NC ≥2kb" in out
    assert "(≥4000 bp)" in out


def test_run_with_another_depth_table_is_logged(workspace, capsys):
    tmp_path, config = workspace
    card_depth = tmp_path / "data" / "toy-dev" / "depth.tsv"
    other = tmp_path / "other-depth.tsv"
    shutil.copy(card_depth, other)
    argv = ["run", "--dataset", "toy-dev", "--config", str(config)]
    assert binbench_main([*argv, "--label", "card"]) == 0
    assert binbench_main([*argv, "--label", "other", "--depth", str(other)]) == 0
    card, alt = runs(tmp_path)
    assert card["depth_override"] is None
    from binner.pipeline import sha256_file

    assert alt["depth_override"] == {"path": str(other), "sha256": sha256_file(other)}
    assert alt["metrics"]["nc"] == card["metrics"]["nc"]  # the same table, so the same bins
    capsys.readouterr()
    assert binbench_main(["table"]) == 0
    assert "other (depth other-depth.tsv)" in capsys.readouterr().out
    # The override is what the binner reads: a table missing a contig fails.
    broken = tmp_path / "broken-depth.tsv"
    broken.write_text("\n".join(card_depth.read_text().splitlines()[:-1]) + "\n")
    with pytest.raises(KeyError):
        binbench_main([*argv, "--depth", str(broken)])


def test_sealed_dataset_refuses_without_milestone(workspace):
    tmp_path, config = workspace
    with pytest.raises(SealedDatasetError):
        binbench_main(["run", "--dataset", "toy-test", "--config", str(config)])
    assert not (tmp_path / "results" / "runs.jsonl").exists()


def test_refs_installs_and_checks_panels(marker_community, test_panel, tmp_path, capsys):
    refs = tmp_path / "refs"
    source = marker_community["panel_path"]
    args = ["refs", "--panel", test_panel.name, "--from", str(source), "--refs", str(refs)]
    assert binbench_main(args) == 0
    assert (refs / test_panel.filename).read_bytes() == source.read_bytes()
    assert "installed" in capsys.readouterr().out
    assert binbench_main(args) == 0
    assert "in place" in capsys.readouterr().out
    # Another file never takes a panel's place.
    wrong = ["refs", "--panel", test_panel.name, "--from", str(marker_community["truth"])]
    with pytest.raises(ValueError, match="SHA-256"):
        binbench_main([*wrong, "--refs", str(tmp_path / "x")])
    with pytest.raises(SystemExit, match="needs --from"):
        binbench_main(["refs", "--panel", test_panel.name, "--refs", str(tmp_path / "y")])
    with pytest.raises(SystemExit, match="unknown panel"):
        binbench_main(["refs", "--panel", "nope"])


def test_run_v0_uses_refs_cache_and_threads(
    marker_community, test_panel, tmp_path, monkeypatch, capsys
):
    cards, data = tmp_path / "cards", tmp_path / "data"
    for name in ("cards", "results", "runs"):
        (tmp_path / name).mkdir()
    (cards / "toy-v0.yaml").write_text(
        "id: toy-v0\ntitle: toy\nrole: dev\nstatus: ready\nkind: simulated\n"
        "source: {}\nhistory: synthetic\n"
        "files: {contigs: contigs.fna, depth: depth.tsv, truth: truth.tsv}\n"
        "protocol: {min_bin_bp: 0}\n"
    )
    (data / "toy-v0").mkdir(parents=True)
    for key in ("contigs", "depth", "truth"):
        shutil.copy(marker_community[key], data / "toy-v0" / marker_community[key].name)
    (data / "refs").mkdir()
    shutil.copy(marker_community["panel_path"], data / "refs" / test_panel.filename)
    monkeypatch.setenv("BINNER_DATASETS", str(cards))
    monkeypatch.setenv("BINNER_DATA", str(data))
    monkeypatch.delenv("BINNER_REFS", raising=False)
    monkeypatch.setenv("BINNER_RESULTS", str(tmp_path / "results"))
    monkeypatch.setenv("BINNER_RUNS", str(tmp_path / "runs"))
    config = tmp_path / "v0.yaml"
    config.write_text(
        "method: v0\nmin_contig_length: 1000\nmarkers: test-panel\nknn_k: 10\n"
        "leiden_percentiles: [100]\nleiden_bandwidths: [1.0]\nleiden_resolutions: [0.05]\n"
        "min_bin_bp: 0\n"
    )
    argv = ["run", "--dataset", "toy-v0", "--config", str(config), "--threads", "2"]
    assert binbench_main([*argv, "--label", "v0"]) == 0
    record = runs(tmp_path)[0]
    assert record["metrics"]["nc"] == 3
    assert record["binner_stats"]["threads"] == 2
    assert record["binner_stats"]["markers"]["cache"] == "written"
    assert list((tmp_path / "runs" / "cache").glob("markers-*.tsv"))
    assert (tmp_path / "runs" / record["run_id"] / "binner" / "candidates.npz").exists()
    assert binbench_main(argv) == 0
    assert runs(tmp_path)[1]["binner_stats"]["markers"]["cache"] == "hit"
    capsys.readouterr()
