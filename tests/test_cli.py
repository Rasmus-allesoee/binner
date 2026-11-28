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


def test_sealed_dataset_refuses_without_milestone(workspace):
    tmp_path, config = workspace
    with pytest.raises(SealedDatasetError):
        binbench_main(["run", "--dataset", "toy-test", "--config", str(config)])
    assert not (tmp_path / "results" / "runs.jsonl").exists()
