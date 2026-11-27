"""The dataset registry, the sealed-test guard, the run log and the product/harness boundary."""

import ast
from pathlib import Path

import pytest

from binbench.datasets import Dataset, load_card, load_registry, repo_root
from binbench.runlog import SealedDatasetError, check_access, log_run, read_runs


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
