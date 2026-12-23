"""The dataset registry, the sealed-test guard, the run log and the product/harness boundary."""

import ast
import subprocess
from pathlib import Path

import pytest

from binbench.datasets import Dataset, load_card, load_registry, repo_root
from binbench.runlog import SealedDatasetError, check_access, git_state, log_run, read_runs


def make(role: str) -> Dataset:
    return Dataset(
        id="x", title="x", role=role, status="ready", kind="simulated", source={}, history=""
    )


def test_registry_cards_are_valid():
    registry = load_registry()
    assert registry, "datasets/ should contain at least one card"
    for ds in registry.values():
        assert ds.role in ("dev", "test", "excluded")


def test_card_rejects_unknown_keys(tmp_path):
    card = tmp_path / "bad.yaml"
    card.write_text(
        "id: bad\ntitle: t\nrole: dev\nstatus: planned\nkind: simulated\n"
        "source: {}\nhistory: h\ncolour: red\n"
    )
    with pytest.raises(ValueError, match="unknown keys"):
        load_card(card)


def test_card_rejects_unknown_protocol_keys(tmp_path):
    card = tmp_path / "bad.yaml"
    card.write_text(
        "id: bad\ntitle: t\nrole: dev\nstatus: planned\nkind: simulated\n"
        "source: {}\nhistory: h\nprotocol: {min_bin_size: 5}\n"
    )
    with pytest.raises(ValueError, match="unknown protocol keys"):
        load_card(card)
    card.write_text(
        "id: bad\ntitle: t\nrole: dev\nstatus: planned\nkind: simulated\n"
        "source: {}\nhistory: h\nprotocol: {min_contig_bp: 0, secondary_min_contig_bp: 2000}\n"
    )
    assert load_card(card).protocol["secondary_min_contig_bp"] == 2000


def test_test_sets_are_sealed():
    clean = {"commit": "abc", "dirty": False}
    check_access(make("dev"), None, {"commit": None, "dirty": True})  # dev: always allowed
    with pytest.raises(SealedDatasetError):
        check_access(make("test"), None, clean)
    with pytest.raises(SealedDatasetError):
        check_access(make("test"), "milestone 1", {"commit": "abc", "dirty": True})
    check_access(make("test"), "milestone 1", clean)
    with pytest.raises(SealedDatasetError):
        check_access(make("excluded"), "anything", clean)


def test_test_runs_go_to_the_ledger(tmp_path):
    log_run({"run_id": "r1", "dataset": "d", "dataset_role": "dev"}, results=tmp_path)
    log_run(
        {"run_id": "r2", "dataset": "t", "dataset_role": "test", "milestone": "m"}, results=tmp_path
    )
    assert [r["run_id"] for r in read_runs(tmp_path)] == ["r1", "r2"]
    ledger = (tmp_path / "test-ledger.jsonl").read_text().splitlines()
    assert len(ledger) == 1 and '"r2"' in ledger[0]


def test_harness_logs_do_not_make_the_tree_dirty(tmp_path):
    def git(*args):
        subprocess.run(["git", *args], cwd=tmp_path, check=True, capture_output=True)

    git("init", "-q")
    git("config", "user.email", "t@example.com")
    git("config", "user.name", "t")
    (tmp_path / "results").mkdir()
    (tmp_path / "results" / "runs.jsonl").write_text("")
    (tmp_path / "code.py").write_text("x = 1\n")
    git("add", ".")
    git("commit", "-q", "-m", "init")
    (tmp_path / "results" / "runs.jsonl").write_text('{"run_id": "r1"}\n')
    assert git_state(tmp_path)["dirty"] is False
    (tmp_path / "code.py").write_text("x = 2\n")
    assert git_state(tmp_path)["dirty"] is True


def test_product_never_imports_the_harness():
    """Truth lives only in binbench; the binner package must not depend on it."""
    for path in (repo_root() / "src" / "binner").rglob("*.py"):
        tree = ast.parse(Path(path).read_text())
        for node in ast.walk(tree):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            assert not any(n.split(".")[0] == "binbench" for n in names), f"{path} imports binbench"


def test_read_runs_reads_closed_parts_then_the_active_log(tmp_path):
    (tmp_path / "runs-2026-11.jsonl").write_text('{"run_id": "a"}\n')
    (tmp_path / "runs-2026-12a.jsonl").write_text('{"run_id": "b"}\n')
    log_run({"run_id": "c"}, tmp_path)
    assert [r["run_id"] for r in read_runs(tmp_path)] == ["a", "b", "c"]
    assert (tmp_path / "runs.jsonl").read_text().count("\n") == 1  # appends go to the active log
