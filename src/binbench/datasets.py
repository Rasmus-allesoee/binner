"""The dataset registry: one YAML card per dataset in `datasets/`.

A card records where a dataset comes from, its role, how it is scored and what
our history with it is. Data files live outside Git under the data root
(`$BINNER_DATA`, default `<repo>/data`), in `<data root>/<dataset id>/`.

Roles:
- dev: free to use for development and for choosing between ideas.
- test: sealed. Scoring it needs an explicit milestone reason and a clean Git
  tree, and every access is logged (see binbench.runlog).
- excluded: kept for reference only, not used for scoring.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path

import yaml

ROLES = ("dev", "test", "excluded")
STATUSES = ("planned", "acquired", "ready")
REQUIRED = ("id", "title", "role", "status", "kind", "source", "history")
# Scoring settings a card may set; see binbench.metrics.evaluate and
# evaluate_universes. Absent keys keep the old behaviour: no bin floor, all
# contigs, no sample split, no secondary universe.
PROTOCOL_KEYS = ("min_bin_bp", "min_contig_bp", "split_separator", "secondary_min_contig_bp")


def repo_root() -> Path:
    """The repository root (this package lives in <root>/src/binbench)."""
    return Path(__file__).resolve().parents[2]


def _env_path(name: str, default: Path) -> Path:
    return Path(os.environ.get(name, default)).expanduser()


def data_root() -> Path:
    """Prepared dataset files: $BINNER_DATA, default <repo>/data (ignored by Git)."""
    return _env_path("BINNER_DATA", repo_root() / "data")


def registry_dir() -> Path:
    """Dataset cards: $BINNER_DATASETS, default <repo>/datasets."""
    return _env_path("BINNER_DATASETS", repo_root() / "datasets")


def results_dir() -> Path:
    """Run log and test ledger: $BINNER_RESULTS, default <repo>/results (committed)."""
    return _env_path("BINNER_RESULTS", repo_root() / "results")


def runs_dir() -> Path:
    """Full run outputs: $BINNER_RUNS, default <repo>/runs (ignored by Git)."""
    return _env_path("BINNER_RUNS", repo_root() / "runs")


def refs_dir() -> Path:
    """Declared reference files (marker HMMs): $BINNER_REFS, default <data root>/refs."""
    return _env_path("BINNER_REFS", data_root() / "refs")


def cache_dir() -> Path:
    """Reusable stage outputs (marker tables): <runs dir>/cache."""
    return runs_dir() / "cache"


@dataclass(frozen=True)
class Dataset:
    id: str
    title: str
    role: str
    status: str
    kind: str
    source: dict
    history: str
    files: dict = field(default_factory=dict)
    protocol: dict = field(default_factory=dict)
    published: list = field(default_factory=list)
    notes: str = ""

    @property
    def directory(self) -> Path:
        return data_root() / self.id

    def path(self, key: str) -> Path:
        """Absolute path of a prepared file named in the card's `files` section."""
        if key not in self.files:
            raise KeyError(f"dataset {self.id!r} declares no {key!r} file")
        return self.directory / self.files[key]


def load_card(path: str | Path) -> Dataset:
    path = Path(path)
    data = yaml.safe_load(path.read_text()) or {}
    missing = [k for k in REQUIRED if k not in data]
    if missing:
        raise ValueError(f"{path}: missing required keys {missing}")
    known = set(Dataset.__dataclass_fields__)
    unknown = sorted(set(data) - known)
    if unknown:
        raise ValueError(f"{path}: unknown keys {unknown}")
    if data["role"] not in ROLES:
        raise ValueError(f"{path}: role must be one of {ROLES}")
    if data["status"] not in STATUSES:
        raise ValueError(f"{path}: status must be one of {STATUSES}")
    bad_protocol = sorted(set(data.get("protocol") or {}) - set(PROTOCOL_KEYS))
    if bad_protocol:
        raise ValueError(f"{path}: unknown protocol keys {bad_protocol}; known: {PROTOCOL_KEYS}")
    if path.stem != data["id"]:
        raise ValueError(f"{path}: file name must equal the dataset id {data['id']!r}")
    return Dataset(**data)


def load_registry(directory: str | Path | None = None) -> dict[str, Dataset]:
    """Load every `*.yaml` card in `datasets/`, keyed by id."""
    directory = Path(directory) if directory else registry_dir()
    cards = {}
    for path in sorted(directory.glob("*.yaml")):
        card = load_card(path)
        cards[card.id] = card
    return cards
