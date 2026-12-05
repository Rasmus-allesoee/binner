"""The binning pipeline: config -> contigs -> method -> bins.

Two methods:
- `baseline-hdbscan`, the floor: standardized log TNF and log1p depth clustered
  with HDBSCAN. A transparent reference, not the product.
- `v0` (E049), M2's first binner:
  1. contigs of at least `min_contig_length` bp;
  2. marker genes (`binner.markers`, a declared reference panel, cached);
  3. features: log TNF and log(1 + depth), each z-scored and divided by the
     square root of its width, the depth block times `depth_weight`;
  4. an exact kNN graph and a grid of Leiden runs (`binner.graph`), every
     cluster with a marker gene being a candidate bin, plus every contig of at
     least `singleton_min_bp` as a candidate on its own;
  5. optionally (`long_groups_min_bp`, E050), groups of long contigs joined
     along the kNN graph with marker cannot-links (`binner.groups`), which the
     Leiden runs cannot form; one set of groups per tolerance in
     `long_groups_tolerances` (E053: families allowed on two contigs of a
     group; 0 is E050's strict rule);
  6. DAS Tool selection over that pool (`binner.select`), with its N50
     tie-break or optionally size first (`dastool_tie_break`).

  Optionally (`taxonomy_ranks`, E055), a reference-assisted mode: kNN edges
  between contigs whose taxa (a taxa file, `binner.taxonomy`) differ at one of
  those ranks are dropped before step 4's Leiden grid and step 5's groups.
  Off by default; its results are reported apart from v0's reference-free ones.

  Multi-split inputs (E051): with a sample separator and `multisplit` on,
  candidates never mix samples and each sample is selected on its own
  (`binner.multisplit`). `split-and-cluster` builds steps 4-5 per sample;
  with one sample it is the steps above.

A config is a small YAML file (see configs/). Unknown keys are an error, and so
is a key the chosen method does not use, so a typo or a stray setting can never
silently fall back to a default.

Inputs: an assembly FASTA, a depth TSV (required by `v0`), a config, for `v0`
the reference directory holding the marker panel, for multi-split inputs the
separator between sample and contig name in the ids, and for the taxonomy mode
a taxa file. Outputs in the run
folder: `bins.tsv` and `run.json` (config, version, input checksums, counts,
stage timings and peak memory); `v0` also writes `candidates.npz` (every
Leiden labelling, each contig's sample and the extra candidates, from which
`load_pool` rebuilds the pool for diagnostics) and `selection.tsv` (each
selected bin's source and marker quality).
"""

from __future__ import annotations

import hashlib
import json
import resource
import sys
import time
from dataclasses import dataclass, field, fields
from pathlib import Path

import numpy as np
import yaml

from binner import __version__
from binner.cluster import hdbscan_bins, standardize
from binner.features import abundance_features, kmer_frequencies
from binner.io import read_depth, read_fasta, write_bins

COMMON_KEYS = ("method", "min_contig_length", "kmer_k", "kmer_pseudocount", "min_bin_bp")
METHOD_KEYS = {
    "baseline-hdbscan": (
        *COMMON_KEYS,
        "abundance_transform",
        "abundance_weight",
        "min_cluster_size",
    ),
    "v0": (
        *COMMON_KEYS,
        "depth_weight",
        "markers",
        "marker_min_hmm_coverage",
        "knn_k",
        "leiden_percentiles",
        "leiden_bandwidths",
        "leiden_resolutions",
        "leiden_fix_seeds",
        "seed",
        "singleton_min_bp",
        "dastool_score_threshold",
        "dastool_duplicate_penalty",
        "dastool_megabin_penalty",
        "dastool_max_iter_post_threshold",
        "dastool_tie_break",
        "long_groups_min_bp",
        "long_groups_tolerances",
        "multisplit",
        "taxonomy_ranks",
        "taxonomy_min_length",
        "taxonomy_propagate",
    ),
}
METHODS = tuple(METHOD_KEYS)
# Keys added after a method's first logged runs. Their defaults keep the old
# behaviour and never change, so at the default they are left out of the digest:
# older runs keep the digest they were logged with.
ADDED_KEYS = {
    "baseline-hdbscan": (),
    "v0": (
        "dastool_tie_break",
        "long_groups_min_bp",
        "multisplit",
        "long_groups_tolerances",
        "taxonomy_ranks",
        "taxonomy_min_length",
        "taxonomy_propagate",
    ),
}
TUPLE_KEYS = ("leiden_percentiles", "leiden_bandwidths", "leiden_resolutions")


@dataclass(frozen=True)
class Config:
    """All settings of one binning run.

    Defaults are the `baseline-hdbscan` floor for its keys and E049's v0 values
    for the v0 keys. Only the keys of the chosen method are part of the config's
    identity (`as_dict`, `digest`).
    """

    method: str = "baseline-hdbscan"
    min_contig_length: int = 1500
    kmer_k: int = 4
    kmer_pseudocount: float = 1.0
    min_bin_bp: int = 200_000
    # baseline-hdbscan
    abundance_transform: str = "log1p"
    abundance_weight: float = 1.0
    min_cluster_size: int = 10
    # v0
    depth_weight: float = 4.0
    markers: str = "semibin2-107"
    marker_min_hmm_coverage: float = 0.5
    knn_k: int = 100
    leiden_percentiles: tuple[float, ...] = (50.0, 80.0, 100.0)
    leiden_bandwidths: tuple[float, ...] = (0.25, 0.5, 1.0, 2.0)
    leiden_resolutions: tuple[float, ...] = (1.0, 5.0, 10.0, 30.0, 50.0, 70.0, 90.0, 110.0)
    leiden_fix_seeds: bool = True
    seed: int = 0
    singleton_min_bp: int = 200_000
    long_groups_min_bp: int = 0  # 0: off
    long_groups_tolerances: tuple[int, ...] = (0,)  # one group set per tolerance (E053)
    dastool_score_threshold: float = 0.5
    dastool_duplicate_penalty: float = 0.6
    dastool_megabin_penalty: float = 0.5
    dastool_max_iter_post_threshold: int = 10
    dastool_tie_break: str = "n50"
    multisplit: str = "off"  # off: the input is one sample, even with a separator
    taxonomy_ranks: tuple[str, ...] = ()  # (): off, v0 stays reference-free (E055)
    taxonomy_min_length: int = 2000  # shorter contigs get no taxa from the file
    taxonomy_propagate: bool = False  # kNN-majority taxa for contigs without one

    def __post_init__(self) -> None:
        if self.method not in METHODS:
            raise ValueError(f"unknown method {self.method!r}; available: {METHODS}")
        for key in TUPLE_KEYS:
            object.__setattr__(self, key, tuple(float(x) for x in getattr(self, key)))
        object.__setattr__(self, "long_groups_tolerances", tuple(self.long_groups_tolerances))
        object.__setattr__(self, "taxonomy_ranks", tuple(self.taxonomy_ranks))
        if self.min_contig_length < 1 or self.min_bin_bp < 0 or self.min_cluster_size < 2:
            raise ValueError("min_contig_length >= 1, min_bin_bp >= 0 and min_cluster_size >= 2")
        foreign = [
            f.name
            for f in fields(self)
            if f.name not in METHOD_KEYS[self.method] and getattr(self, f.name) != f.default
        ]
        if foreign:
            raise ValueError(f"settings {foreign} do not apply to method {self.method!r}")
        if self.method == "v0":
            self._check_v0()

    def _check_v0(self) -> None:
        if self.depth_weight < 0 or self.knn_k < 1 or self.singleton_min_bp < 0:
            raise ValueError("depth_weight >= 0, knn_k >= 1 and singleton_min_bp >= 0")
        if not 0 < self.marker_min_hmm_coverage <= 1:
            raise ValueError("marker_min_hmm_coverage must be in (0, 1]")
        if not (self.leiden_percentiles and self.leiden_bandwidths and self.leiden_resolutions):
            raise ValueError("the Leiden grid needs at least one value per axis")
        if self.long_groups_min_bp < 0:
            raise ValueError("long_groups_min_bp must be >= 0 (0 turns long-contig groups off)")
        tolerances = self.long_groups_tolerances
        if (
            not tolerances
            or any(not isinstance(t, int) or isinstance(t, bool) or t < 0 for t in tolerances)
            or len(set(tolerances)) != len(tolerances)
        ):
            raise ValueError("long_groups_tolerances must be distinct integers >= 0, at least one")
        from binner.taxonomy import RANKS

        ranks = self.taxonomy_ranks
        if any(r not in RANKS for r in ranks) or len(set(ranks)) != len(ranks):
            raise ValueError(f"taxonomy_ranks must be distinct ranks from {RANKS}")
        if not isinstance(self.taxonomy_min_length, int) or self.taxonomy_min_length < 0:
            raise ValueError("taxonomy_min_length must be an integer >= 0")
        if not isinstance(self.taxonomy_propagate, bool):
            raise ValueError("taxonomy_propagate must be true or false")
        if self.taxonomy_propagate and not ranks:
            raise ValueError("taxonomy_propagate needs taxonomy_ranks")
        from binner.multisplit import MODES

        if self.multisplit not in MODES:
            raise ValueError(f"multisplit must be one of {MODES}, not {self.multisplit!r}")
        self.leiden_runs()  # LeidenRun and DasToolParams validate their own values
        self.dastool_params()

    def leiden_runs(self):
        from binner.graph import LeidenRun

        return [
            LeidenRun(p, b, r)
            for p in self.leiden_percentiles
            for b in self.leiden_bandwidths
            for r in self.leiden_resolutions
        ]

    def dastool_params(self):
        from binner.select import DasToolParams

        return DasToolParams(
            score_threshold=self.dastool_score_threshold,
            duplicate_penalty=self.dastool_duplicate_penalty,
            megabin_penalty=self.dastool_megabin_penalty,
            max_iter_post_threshold=self.dastool_max_iter_post_threshold,
            tie_break=self.dastool_tie_break,
        )

    @classmethod
    def from_yaml(cls, path: str | Path) -> Config:
        data = yaml.safe_load(Path(path).read_text()) or {}
        known = {f.name for f in fields(cls)}
        unknown = sorted(set(data) - known)
        if unknown:
            raise ValueError(f"{path}: unknown config keys {unknown}")
        method = data.get("method", cls.method)
        if method in METHOD_KEYS:
            unused = sorted(set(data) - set(METHOD_KEYS[method]))
            if unused:
                raise ValueError(f"{path}: keys {unused} do not apply to method {method!r}")
        return cls(**data)

    def as_dict(self) -> dict:
        """The chosen method's settings (lists for tuples), as recorded in run.json."""
        out = {}
        for key in METHOD_KEYS[self.method]:
            value = getattr(self, key)
            out[key] = list(value) if isinstance(value, tuple) else value
        return out

    def digest(self) -> str:
        """Short stable hash of the method's settings, for logs and caches.

        Keys in `ADDED_KEYS` count only when they differ from their default.
        """
        defaults = {f.name: f.default for f in fields(self)}
        settings = {
            k: v
            for k, v in self.as_dict().items()
            if not (k in ADDED_KEYS[self.method] and getattr(self, k) == defaults[k])
        }
        payload = json.dumps(settings, sort_keys=True).encode()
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
    artifacts: dict = field(default_factory=dict)


def _read_contigs(contigs_path, min_length: int):
    ids, seqs, total, total_bp = [], [], 0, 0
    for name, seq in read_fasta(contigs_path):
        total += 1
        total_bp += len(seq)
        if len(seq) >= min_length:
            ids.append(name)
            seqs.append(seq)
    return ids, seqs, total, total_bp


def _floor(ids, seqs, lengths, depth_path, config: Config, timings: dict):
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
    return binning, {"samples": n_samples, "bins": len(kept)}, {}


def v0_features(seqs, depth: np.ndarray, config: Config) -> np.ndarray:
    """Log TNF and log(1 + depth), z-scored, block-scaled, depth weighted (float32)."""
    tnf = standardize(np.log(kmer_frequencies(seqs, config.kmer_k, config.kmer_pseudocount)))
    dep = standardize(np.log1p(depth))
    return np.hstack(
        [tnf / np.sqrt(tnf.shape[1]), config.depth_weight * dep / np.sqrt(dep.shape[1])]
    ).astype(np.float32)


def candidate_pool(
    labels: np.ndarray, has_marker: np.ndarray, lengths: np.ndarray, singleton_min_bp: int
) -> list[tuple[str, np.ndarray]]:
    """Every cluster with a marker gene from each Leiden run, then the long contigs alone.

    Names: `L<run>.<cluster>` and `S.<contig index>`. Earlier candidates win ties
    of identical contig sets in selection.
    """
    pool: list[tuple[str, np.ndarray]] = []
    for r, row in enumerate(labels):
        if not len(row):
            continue
        marked = np.bincount(row, weights=has_marker.astype(np.float64)) > 0
        order = np.argsort(row, kind="stable")
        bounds = np.flatnonzero(np.diff(row[order])) + 1
        for members in np.split(order, bounds):
            label = row[members[0]]
            if marked[label]:
                pool.append((f"L{r}.{label}", members))
    for i in np.flatnonzero(lengths >= singleton_min_bp):
        pool.append((f"S.{i}", np.array([i])))
    return pool


def load_pool(path: str | Path, singleton_min_bp: int) -> list[tuple[str, np.ndarray]]:
    """A v0 run's candidate pool, in pipeline order, rebuilt from its `candidates.npz`."""
    npz = np.load(path)
    pool = candidate_pool(npz["labels"], npz["has_marker"], npz["lengths"], singleton_min_bp)
    offsets, members = npz["extra_offsets"], npz["extra_members"]
    for k, name in enumerate(npz["extra_names"]):
        pool.append((str(name), members[offsets[k] : offsets[k + 1]].astype(np.int64)))
    return pool


def _peak_mb() -> dict[str, float]:
    """Peak resident memory so far (MB): this process, and its largest finished child."""
    unit = 1 if sys.platform == "darwin" else 1024  # ru_maxrss: bytes on macOS, KiB on Linux
    own = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * unit / 1e6
    child = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * unit / 1e6
    return {"self": round(own, 1), "children": round(child, 1)}


def _v0(
    ids,
    seqs,
    lengths,
    depth_path,
    config: Config,
    timings: dict,
    *,
    refs_dir,
    cache_dir,
    threads,
    separator,
    taxonomy_path=None,
):
    from binner.graph import knn, knn_edges, leiden_grid, leiden_workers
    from binner.groups import long_contig_groups
    from binner.markers import PANELS, find_markers, reference_path
    from binner.multisplit import (
        pool_by_sample,
        same_sample_edges,
        sample_index,
        stack_labels,
    )
    from binner.select import dastool

    if depth_path is None:
        raise ValueError("method v0 needs a depth table")
    if config.markers not in PANELS:
        raise ValueError(f"unknown marker panel {config.markers!r}; available: {sorted(PANELS)}")
    n = len(ids)
    stats: dict = {}
    memory: dict = {}
    samples, sample_names = sample_index(ids, None if config.multisplit == "off" else separator)

    t0 = time.perf_counter()
    panel = PANELS[config.markers]
    table, stats["markers"] = find_markers(
        ids,
        seqs,
        panel,
        reference_path(panel, refs_dir),
        min_hmm_coverage=config.marker_min_hmm_coverage,
        threads=threads,
        cache_dir=cache_dir,
    )
    counts = table.counts(n)
    has_marker = np.asarray(counts.sum(axis=1)).ravel() > 0
    timings["markers"] = time.perf_counter() - t0
    memory["markers"] = _peak_mb()

    taxa = None  # rank -> label per contig, for the taxonomy mode (E055)
    if config.taxonomy_ranks:
        from binner.taxonomy import conflicting, propagate, read_taxa

        if taxonomy_path is None:
            raise ValueError("the config sets taxonomy_ranks; give a taxa file (--taxonomy)")
        taxa = read_taxa(taxonomy_path, ids, config.taxonomy_ranks)
        for lab in taxa.values():
            lab[lengths < config.taxonomy_min_length] = -1
        stats["taxonomy"] = {
            "ranks": list(config.taxonomy_ranks),
            "contigs_with_taxa": {r: int((lab >= 0).sum()) for r, lab in taxa.items()},
            "edges_cut": 0,
        }
    elif taxonomy_path is not None:
        raise ValueError("a taxa file was given, but the config sets no taxonomy_ranks")

    t0 = time.perf_counter()
    depth = read_depth(depth_path)
    stats["samples"] = len(depth.samples)
    x = v0_features(seqs, depth.rows(ids), config)
    del depth
    timings["features"] = time.perf_counter() - t0
    memory["features"] = _peak_mb()

    # Graphs: one per sample (split-and-cluster, and `off` with its single sample).
    runs = config.leiden_runs()
    graph_sets = [np.flatnonzero(samples == s) for s in range(len(sample_names))]
    timings["knn"] = timings["leiden"] = 0.0
    parts, edges, seed_sets, graphs = [], [], [], []
    for idx in graph_sets:
        m = len(idx)
        seeds = table.seed_contigs(within=idx)
        seed_sets.append(seeds)
        entry = {"contigs": int(m), "edges": 0}
        if m >= 2:
            t0 = time.perf_counter()
            xs = x if m == n else x[idx]
            lu, lv, ld = knn_edges(*knn(xs, min(config.knn_k, m - 1), threads=threads))
            del xs
            if taxa is not None:
                local = [lab[idx] for lab in taxa.values()]
                if config.taxonomy_propagate:
                    local = [propagate(lu, lv, lab) for lab in local]
                keep = ~conflicting(lu, lv, local)
                stats["taxonomy"]["edges_cut"] += int(len(lu) - keep.sum())
                lu, lv, ld = lu[keep], lv[keep], ld[keep]
            entry["knn_seconds"] = round(time.perf_counter() - t0, 3)
            timings["knn"] += time.perf_counter() - t0
            t0 = time.perf_counter()
            fixed = None
            if config.leiden_fix_seeds and len(seeds):
                fixed = np.zeros(m, dtype=bool)
                fixed[np.searchsorted(idx, seeds)] = True
            labels = leiden_grid(
                m, lu, lv, ld, lengths[idx], runs, seed=config.seed, fixed=fixed, threads=threads
            )
            entry["leiden_seconds"] = round(time.perf_counter() - t0, 3)
            entry["leiden_workers"] = leiden_workers(len(lu), len(runs), threads)
            timings["leiden"] += time.perf_counter() - t0
            entry["edges"] = int(len(lu))
            edges.append((lu, lv, ld) if m == n else (idx[lu], idx[lv], ld))
        else:
            labels = np.zeros((len(runs), m), dtype=np.int32)
        parts.append((idx, labels))
        graphs.append(entry)
    del x
    memory["graph"] = _peak_mb()
    labels = stack_labels(parts, len(runs), n)
    del parts
    if edges:
        u, v, d = (np.concatenate(e) for e in zip(*edges, strict=True))
    else:
        u, v, d = np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.float64)
    del edges
    if n >= 2:
        stats["graph_edges"] = int(len(u))

    pool = candidate_pool(labels, has_marker, lengths, config.singleton_min_bp)
    extra: list[tuple[str, np.ndarray]] = []
    if config.long_groups_min_bp and n >= 2:
        gu, gv, gd = same_sample_edges(u, v, d, samples)
        for tolerance in config.long_groups_tolerances:
            extra += long_contig_groups(
                lengths, counts, gu, gv, gd, config.long_groups_min_bp,
                max_duplicated=tolerance, prefix="G" if tolerance == 0 else f"G{tolerance}",
            )  # fmt: skip
        stats["long_groups"] = len(extra)
    pool += extra
    del u, v, d

    # Selection, one sample at a time: candidates of different samples share no
    # contig, and each sample gets DAS Tool's full stopping rule.
    t0 = time.perf_counter()
    selected = []
    stats["selection"] = {}
    per_sample = []
    for s, part in enumerate(pool_by_sample(pool, samples, len(sample_names))):
        chosen, part_stats = dastool(part, counts, lengths, config.dastool_params())
        selected += chosen
        for key, value in part_stats.items():
            stats["selection"][key] = stats["selection"].get(key, 0) + value
        members = samples == s
        per_sample.append(
            {
                "name": sample_names[s],
                "contigs": int(members.sum()),
                "bp": int(lengths[members].sum()),
                "candidates": len(part),
                "selected": len(chosen),
            }
        )
    timings["select"] = time.perf_counter() - t0
    memory["select"] = _peak_mb()

    binning: dict[str, str] = {}
    rows = []
    kept = [s for s in selected if s.size >= config.min_bin_bp]
    for number, s in enumerate(kept, start=1):
        bin_id = f"bin_{number:05d}"
        for i in s.contigs:
            binning[ids[i]] = bin_id
        rows.append((bin_id, s))
    seeds = np.sort(np.concatenate(seed_sets)) if seed_sets else np.zeros(0, dtype=np.int64)
    stats.update(
        seeds=int(len(seeds)),
        leiden_runs=len(runs),
        clusters_per_run=[int(len(np.unique(r))) for r in labels],
        bins=len(kept),
        multisplit={
            "mode": config.multisplit,
            "samples": list(sample_names),
            "per_sample": per_sample,
            "graphs": graphs,
        },
        peak_memory_mb=memory,
    )
    artifacts = {
        "labels": labels,
        "runs": runs,
        "seeds": seeds,
        "has_marker": has_marker,
        "extra": extra,
        "selection": rows,
        "samples": samples,
        "sample_names": sample_names,
    }
    return binning, stats, artifacts


def bin_contigs(
    contigs_path: str | Path,
    depth_path: str | Path | None,
    config: Config,
    *,
    refs_dir: str | Path | None = None,
    cache_dir: str | Path | None = None,
    threads: int = 1,
    separator: str | None = None,
    taxonomy_path: str | Path | None = None,
) -> RunResult:
    """Run the configured method; return the binning and run statistics (no files written).

    `separator` marks a multi-split input (contig ids `<sample><separator><name>`);
    v0 uses it when `config.multisplit` is on, and the floor ignores it.
    `taxonomy_path` is the taxa file of v0's taxonomy mode (`taxonomy_ranks`).
    """
    timings: dict[str, float] = {}
    t0 = time.perf_counter()
    ids, seqs, total, total_bp = _read_contigs(contigs_path, config.min_contig_length)
    lengths = np.array([len(s) for s in seqs], dtype=np.int64)
    timings["read"] = time.perf_counter() - t0
    if config.method == "baseline-hdbscan":
        if taxonomy_path is not None:
            raise ValueError("method baseline-hdbscan takes no taxa file")
        binning, method_stats, artifacts = _floor(ids, seqs, lengths, depth_path, config, timings)
    else:
        binning, method_stats, artifacts = _v0(
            ids,
            seqs,
            lengths,
            depth_path,
            config,
            timings,
            refs_dir=refs_dir,
            cache_dir=cache_dir,
            threads=threads,
            separator=separator,
            taxonomy_path=taxonomy_path,
        )
    index = {c: i for i, c in enumerate(ids)}
    artifacts.update(ids=ids, lengths=lengths)
    stats = {
        "contigs_total": total,
        "bp_total": total_bp,
        "contigs_eligible": len(ids),
        "bp_eligible": int(lengths.sum()),
        **method_stats,
        "contigs_binned": len(binning),
        "bp_binned": int(sum(lengths[index[c]] for c in binning)),
        "threads": threads,
        "seconds": {k: round(v, 3) for k, v in timings.items()},
    }
    return RunResult(binning, stats, artifacts)


def _write_v0_artifacts(out: Path, artifacts: dict) -> None:
    runs = artifacts["runs"]
    extra = artifacts["extra"]
    sizes = [len(m) for _, m in extra]
    np.savez_compressed(
        out / "candidates.npz",
        ids=np.array(artifacts["ids"]),
        lengths=artifacts["lengths"],
        labels=artifacts["labels"],
        runs=np.array([[r.percentile, r.bandwidth, r.resolution] for r in runs]).reshape(-1, 3),
        seeds=artifacts["seeds"],
        has_marker=artifacts["has_marker"],
        samples=artifacts["samples"].astype(np.int32),
        sample_names=np.array(artifacts["sample_names"], dtype=str),
        extra_names=np.array([name for name, _ in extra], dtype=str),
        extra_offsets=np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64),
        extra_members=(
            np.concatenate([m for _, m in extra]).astype(np.int32)
            if extra
            else np.zeros(0, dtype=np.int32)
        ),
    )
    with open(out / "selection.tsv", "w") as fh:
        fh.write(
            "bin_id\tsource\ttrimmed\tcontigs\tsize\tn50\tcompleteness\tcontamination\tscore\n"
        )
        for bin_id, s in artifacts["selection"]:
            fh.write(
                f"{bin_id}\t{s.name}\t{int(s.trimmed)}\t{len(s.contigs)}\t{s.size}\t{s.n50}\t"
                f"{s.quality.completeness:.2f}\t{s.quality.contamination:.2f}\t{s.score:.4f}\n"
            )


def run(
    contigs_path: str | Path,
    depth_path: str | Path | None,
    config: Config,
    out_dir: str | Path,
    *,
    refs_dir: str | Path | None = None,
    cache_dir: str | Path | None = None,
    threads: int = 1,
    separator: str | None = None,
    taxonomy_path: str | Path | None = None,
) -> RunResult:
    """Bin contigs and write `bins.tsv`, `run.json` and the method's extra files into `out_dir`."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    result = bin_contigs(
        contigs_path, depth_path, config,
        refs_dir=refs_dir, cache_dir=cache_dir, threads=threads, separator=separator,
        taxonomy_path=taxonomy_path,
    )  # fmt: skip
    write_bins(out / "bins.tsv", result.binning)
    if config.method == "v0":
        _write_v0_artifacts(out, result.artifacts)
    record = {
        "binner_version": __version__,
        "config": config.as_dict(),
        "config_digest": config.digest(),
        "inputs": {
            "contigs": {"path": str(contigs_path), "sha256": sha256_file(contigs_path)},
            "depth": None
            if depth_path is None
            else {"path": str(depth_path), "sha256": sha256_file(depth_path)},
            "separator": separator,
            "taxonomy": None
            if taxonomy_path is None
            else {"path": str(taxonomy_path), "sha256": sha256_file(taxonomy_path)},
        },
        "reference_assisted": taxonomy_path is not None,
        "stats": result.stats,
    }
    (out / "run.json").write_text(json.dumps(record, indent=1) + "\n")
    return result
