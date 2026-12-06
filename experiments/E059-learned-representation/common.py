"""E059: shared loading for the representation diagnostics (steps 2 and 3).

Truth is used here only, on dev sites. Nothing in this folder feeds `src/binner`.

For one multi-split dev site, `load_site` returns v0's eligible contigs (>= 1 kb) as E058's
beside run (label `E058-asm-em-beside`, the working depth, D037) saw them:
- ids, lengths, samples (the run's `candidates.npz` order);
- canonical 3-, 4- and 5-mer counts from `kmers/` (Rust; checked equal to
  `binner.features.kmer_counts`), read from `scratch/E059/<site>/kmers.*`;
- the working depth table (`files.depth_card_asm_em`: 10 card columns, then 10
  per-assembly EM columns);
- truth: each contig's genome, its per-sample copy, the genome's species and genus
  (E054's genome-taxonomy table);
- each copy's class under the beside run: `NC` (a selected NC bin recovers it), E054's
  loss classes for reachable copies it misses (in pool, not selected; twin; contaminated;
  short-, mid-, long-contig), `not reachable`, or `unknown` (no genome).

`v0_features` builds v0's own feature space (z-scored log TNF / sqrt(136), and 4 x
z-scored log1p depth / sqrt(columns)); `knn` finds each contig's nearest neighbours within
its sample (exact, float32).
"""

from __future__ import annotations

import csv
import importlib.util
import json
import sys
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from binbench.datasets import load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.cluster import standardize
from binner.io import read_bins, read_depth

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRATCH = ROOT / "scratch" / "E059"
SITES = ("cami2-gastrointestinal", "cami2-skin", "cami2-oral")
LABEL = "E058-asm-em-beside"
K = 10
BANDS = ((1000, 1500), (1500, 2500), (2500, 5000), (5000, 10_000), (10_000, 50_000),
         (50_000, 10**12))  # fmt: skip
BAND_NAMES = ("1-1.5 kb", "1.5-2.5 kb", "2.5-5 kb", "5-10 kb", "10-50 kb", ">=50 kb")
CLASSES = ("NC", "in pool, not selected", "twin", "contaminated", "short-contig",
           "mid-contig", "long-contig", "not reachable", "unknown")  # fmt: skip
KMER_SLICES = {3: slice(0, 32), 4: slice(32, 168), 5: slice(168, 680)}

_spec = importlib.util.spec_from_file_location(
    "e054_headroom", ROOT / "experiments" / "E054-taxonomy-headroom" / "headroom.py"
)
hr = importlib.util.module_from_spec(_spec)
sys.modules["e054_headroom"] = hr
_spec.loader.exec_module(hr)
d51 = hr.d51


@dataclass
class Site:
    name: str
    run_id: str
    ids: list
    lengths: np.ndarray  # int64
    samples: np.ndarray  # int, the run's sample index
    counts: np.ndarray  # (n, 680) uint32: 3-, 4-, 5-mer canonical counts
    depth: np.ndarray  # (n, 20) float64, the working depth
    genome: np.ndarray  # genome id per contig, UNKNOWN_GENOME if none
    copy: np.ndarray  # int copy index per contig (-1: unknown)
    species: np.ndarray  # species taxid per contig (-1: unknown)
    genus: np.ndarray  # genus taxid per contig (-1: unknown)
    cls: np.ndarray  # class index (CLASSES) per contig

    def band(self) -> np.ndarray:
        out = np.zeros(len(self.lengths), dtype=np.int64)
        for b, (lo, _) in enumerate(BANDS):
            out[self.lengths >= lo] = b
        return out


def logfreq(counts: np.ndarray, pseudocount: float = 1.0) -> np.ndarray:
    """log of `binner.features.kmer_frequencies` (float32, as v0 computes it)."""
    c = counts.astype(np.float64) + pseudocount
    return np.log((c / c.sum(axis=1, keepdims=True)).astype(np.float32))


def v0_blocks(counts: np.ndarray, depth: np.ndarray, depth_weight: float = 4.0):
    """v0's two feature blocks: z-scored log TNF / sqrt(136), weighted z-scored log depth."""
    tnf = standardize(logfreq(counts[:, KMER_SLICES[4]]))
    dep = standardize(np.log1p(depth))
    return tnf / np.sqrt(tnf.shape[1]), depth_weight * dep / np.sqrt(dep.shape[1])


def knn(x: np.ndarray, samples: np.ndarray, k: int = K, rows: int = 1024,
        query: np.ndarray | None = None) -> np.ndarray:
    """Each row's k nearest rows of the same sample (squared Euclidean, float32, exact).

    With `query` (a boolean mask), only those rows get neighbours (others stay -1), still
    searched among all rows of their sample. Returns global row indices, (n, k), nearest
    first; ties broken by NumPy's partition.
    """
    x = np.ascontiguousarray(x, dtype=np.float32)
    out = np.full((len(x), k), -1, dtype=np.int64)
    for s in np.unique(samples):
        idx = np.flatnonzero(samples == s)
        if len(idx) <= k:
            continue
        xs = x[idx]
        norms = np.einsum("ij,ij->i", xs, xs)
        local = np.arange(len(idx)) if query is None else np.flatnonzero(query[idx])
        for start in range(0, len(local), rows):
            q = local[start:start + rows]
            d = norms[q, None] + norms[None, :] - 2.0 * (xs[q] @ xs.T)
            d[np.arange(len(q)), q] = np.inf
            part = np.argpartition(d, k, axis=1)[:, :k]
            order = np.argsort(np.take_along_axis(d, part, axis=1), axis=1)
            out[idx[q]] = idx[np.take_along_axis(part, order, axis=1)]
    return out


def same_share(nbr: np.ndarray, copy: np.ndarray) -> np.ndarray:
    """Share of each row's neighbours from its own genome copy (NaN for unknown rows)."""
    share = (copy[nbr] == copy[:, None]).mean(axis=1)
    share[(copy < 0) | (nbr[:, 0] < 0)] = np.nan
    return share


def reach_cap(copy: np.ndarray, k: int = K) -> np.ndarray:
    """The most a contig's share can be: min(k, its copy's other contigs) / k (E044)."""
    cap = np.zeros(len(copy))
    m = copy >= 0
    sizes = np.bincount(copy[m])
    cap[m] = np.minimum(k, sizes[copy[m]] - 1) / k
    return cap


def mean(values: np.ndarray, mask: np.ndarray, weights: np.ndarray, cap: np.ndarray) -> dict:
    """Mean share over masked contigs by count and by bp; `norm` divides by the reachable cap.

    Contigs whose copy has no other contig (cap 0) count in `share` but not in `norm`.
    """
    m = mask & ~np.isnan(values)
    if not m.any():
        return {"n": 0}
    c = m & (cap > 0)
    out = {"n": int(m.sum()), "bp": int(weights[m].sum()),
           "share": round(float(values[m].mean()), 4),
           "share_bp": round(float(np.average(values[m], weights=weights[m])), 4)}  # fmt: skip
    if c.any():
        norm = values[c] / cap[c]
        out |= {"norm": round(float(norm.mean()), 4),
                "norm_bp": round(float(np.average(norm, weights=weights[c])), 4)}  # fmt: skip
    return out


def tables(share: np.ndarray, site, cap: np.ndarray) -> dict:
    """`mean` overall, by length band, by class and by class and band."""
    known, band, cls, bp = site.copy >= 0, site.band(), site.cls, site.lengths.astype(float)
    return {
        "all": mean(share, known, bp, cap),
        "by_band": {b: mean(share, known & (band == i), bp, cap)
                    for i, b in enumerate(BAND_NAMES)},
        "by_class": {c: mean(share, cls == i, bp, cap) for i, c in enumerate(CLASSES)},
        "by_class_band": {
            c: {b: mean(share, (cls == i) & (band == j), bp, cap)
                for j, b in enumerate(BAND_NAMES)}
            for i, c in enumerate(CLASSES) if c != "unknown"
        },
    }  # fmt: skip


def _classes(site: str, ds, run, truth, split_truth, origin, taxa, tnf_z) -> dict:
    """(sample, genome) -> class under the beside run; cached in scratch."""
    path = SCRATCH / site / "classes.json"
    if path.exists():
        rows = json.loads(path.read_text())
        if rows["run"] == run.record["run_id"]:
            return {tuple(k.split("\t")): v for k, v in rows["classes"].items()}
    bins = read_bins(run.dir / "bins.tsv")
    numbers, selected = hr.score(bins, truth, ds.protocol)
    if numbers["nc"] != run.record["metrics"]["nc"]:
        raise SystemExit(f"{site}: rescored NC {numbers['nc']} != {run.record['metrics']['nc']}")

    def profiles(_ds, _run, split_truth_, origin_, wanted):
        """E051's TNF centres and spreads, from the precomputed log TNF."""
        key_of = np.array([split_truth_.contig_genome.get(c, UNKNOWN_GENOME) for c in run.ids])
        out = {}
        for key in {k for k, p in origin_.items() if p in wanted}:
            m = key_of == key
            w = run.lengths[m].astype(np.float64)
            centre = np.average(tnf_z[m], axis=0, weights=w)
            spread = float(np.average(np.linalg.norm(tnf_z[m] - centre, axis=1), weights=w))
            out[origin_[key]] = (centre, spread)
        return out

    d51.tnf_profiles = profiles
    missed, _, _ = hr.loss_classes(ds, run, run.pool(), selected, truth, split_truth, origin,
                                   taxa)  # fmt: skip
    classes = {p: "NC" for p in selected} | missed
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"run": run.record["run_id"], "nc": numbers["nc"],
                                "classes": {"\t".join(k): v for k, v in classes.items()}}))  # fmt: skip
    return classes


def load_site(site: str, with_classes: bool = True) -> Site:
    t0 = time.perf_counter()
    ds = load_registry()[site]
    run = d51.Run(d51.latest(site, LABEL))
    ids = run.ids
    prefix = SCRATCH / site / "kmers"
    kmer_ids = [line.split("\t")[0] for line in open(f"{prefix}.ids.tsv")]
    counts = np.fromfile(f"{prefix}.u32", dtype="<u4").reshape(len(kmer_ids), 680)
    pos = {c: i for i, c in enumerate(kmer_ids)}
    counts = counts[np.array([pos[c] for c in ids])]
    depth = read_depth(ds.path("depth_card_asm_em")).rows(ids)
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    taxa = defaultdict(dict)
    with open(hr.TAXONOMY) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == site:
                taxa[rec["genome_id"]] = {"species": rec["species_taxid"],
                                          "genus": rec["genus_taxid"]}  # fmt: skip
    keys = [split_truth.contig_genome.get(c, UNKNOWN_GENOME) for c in ids]
    copy_index: dict[str, int] = {}
    copy = np.array([-1 if k == UNKNOWN_GENOME else copy_index.setdefault(k, len(copy_index))
                     for k in keys], dtype=np.int64)  # fmt: skip
    genome = np.array([UNKNOWN_GENOME if k == UNKNOWN_GENOME else origin[k][1] for k in keys])

    def tax(rank: str) -> np.ndarray:
        return np.array([int(taxa[g][rank]) if g in taxa and taxa[g].get(rank) else -1
                         for g in genome], dtype=np.int64)  # fmt: skip

    cls = np.full(len(ids), CLASSES.index("unknown"), dtype=np.int64)
    if with_classes:
        tnf_z = standardize(logfreq(counts[:, KMER_SLICES[4]]))
        classes = _classes(site, ds, run, truth, split_truth, origin, taxa, tnf_z)
        for i, k in enumerate(keys):
            if k != UNKNOWN_GENOME:
                cls[i] = CLASSES.index(classes.get(origin[k], "not reachable"))
    print(f"{site}: loaded {len(ids)} contigs in {time.perf_counter() - t0:.0f} s", flush=True)
    return Site(site, run.record["run_id"], ids, run.lengths.astype(np.int64), run.samples,
                counts, depth, genome, copy, tax("species"), tax("genus"), cls)  # fmt: skip
