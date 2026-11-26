"""The binning pipeline: config -> features -> clustering -> bins.

A config is a small YAML file (see configs/). Unknown keys are an error, so a
typo can never silently fall back to a default. Every run writes `bins.tsv` and
`run.json` (config, version, input checksums, counts and stage timings).
"""

from __future__ import annotations

import hashlib
import json
import time
from dataclasses import asdict, dataclass, fields
from pathlib import Path

import numpy as np
import yaml

from binner import __version__
from binner.cluster import hdbscan_bins, standardize
from binner.features import abundance_features, kmer_frequencies
from binner.io import read_depth, read_fasta, write_bins

METHODS = ("baseline-hdbscan",)


@dataclass(frozen=True)
class Config:
    """All settings of one binning run. Field defaults are the `baseline-hdbscan` floor."""

    method: str = "baseline-hdbscan"
    min_contig_length: int = 1500
    kmer_k: int = 4
    kmer_pseudocount: float = 1.0
    abundance_transform: str = "log1p"
    abundance_weight: float = 1.0
    min_cluster_size: int = 10
    min_bin_bp: int = 200_000

    def __post_init__(self) -> None:
        if self.method not in METHODS:
            raise ValueError(f"unknown method {self.method!r}; available: {METHODS}")
        if self.min_contig_length < 1 or self.min_bin_bp < 0 or self.min_cluster_size < 2:
            raise ValueError("min_contig_length >= 1, min_bin_bp >= 0 and min_cluster_size >= 2")

    @classmethod
    def from_yaml(cls, path: str | Path) -> Config:
        data = yaml.safe_load(Path(path).read_text()) or {}
        known = {f.name for f in fields(cls)}
        unknown = sorted(set(data) - known)
        if unknown:
            raise ValueError(f"{path}: unknown config keys {unknown}")
        return cls(**data)

    def digest(self) -> str:
        """Short stable hash of the settings, for logs and caches."""
        payload = json.dumps(asdict(self), sort_keys=True).encode()
        return hashlib.sha256(payload).hexdigest()[:12]


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


@dataclass
class RunResult:
    binning: dict[str, str]
    stats: dict


def bin_contigs(
    contigs_path: str | Path, depth_path: str | Path | None, config: Config
) -> RunResult:
    """Run the configured method; return the binning and run statistics (no files written)."""
    timings: dict[str, float] = {}
    t0 = time.perf_counter()
    ids, seqs, total, total_bp = [], [], 0, 0
    for name, seq in read_fasta(contigs_path):
        total += 1
        total_bp += len(seq)
        if len(seq) >= config.min_contig_length:
            ids.append(name)
            seqs.append(seq)
    lengths = np.array([len(s) for s in seqs], dtype=np.int64)
    timings["read"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    comp = np.log(kmer_frequencies(seqs, config.kmer_k, config.kmer_pseudocount))
    blocks = [standardize(comp)]
    n_samples = 0
    if depth_path is not None and ids:
        depth = read_depth(depth_path)
        n_samples = len(depth.samples)
        abun = abundance_features(depth.rows(ids), config.abundance_transform)
        blocks.append(standardize(abun) * config.abundance_weight)
    features = np.hstack(blocks) if ids else np.zeros((0, 1))
    del seqs
    timings["features"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    labels = hdbscan_bins(features, config.min_cluster_size)
    timings["cluster"] = time.perf_counter() - t0

    binning: dict[str, str] = {}
    kept = [
        lab
        for lab in np.unique(labels)
        if lab >= 0 and lengths[labels == lab].sum() >= config.min_bin_bp
    ]
    for new, lab in enumerate(sorted(kept, key=lambda lab: -lengths[labels == lab].sum()), start=1):
        for i in np.flatnonzero(labels == lab):
            binning[ids[i]] = f"bin_{new:05d}"
    stats = {
        "contigs_total": total,
        "bp_total": total_bp,
        "contigs_eligible": len(ids),
        "bp_eligible": int(lengths.sum()),
        "samples": n_samples,
        "bins": len(kept),
        "contigs_binned": len(binning),
        "bp_binned": int(sum(lengths[i] for i, c in enumerate(ids) if c in binning)),
        "seconds": {k: round(v, 3) for k, v in timings.items()},
    }
    return RunResult(binning, stats)


def run(
    contigs_path: str | Path,
    depth_path: str | Path | None,
    config: Config,
    out_dir: str | Path,
) -> RunResult:
    """Bin contigs and write `bins.tsv` and `run.json` into `out_dir`."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    result = bin_contigs(contigs_path, depth_path, config)
    write_bins(out / "bins.tsv", result.binning)
    record = {
        "binner_version": __version__,
        "config": asdict(config),
        "config_digest": config.digest(),
        "inputs": {
            "contigs": {"path": str(contigs_path), "sha256": sha256_file(contigs_path)},
            "depth": None
            if depth_path is None
            else {"path": str(depth_path), "sha256": sha256_file(depth_path)},
        },
        "stats": result.stats,
    }
    (out / "run.json").write_text(json.dumps(record, indent=1) + "\n")
    return result
