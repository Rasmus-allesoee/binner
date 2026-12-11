"""E061: shared loading, replay and scoring for the offline selection and surgery work.

Truth is used here only, on dev sites. Nothing in this folder feeds `src/binner`.

For one multi-split dev site and one logged baseline run (`BASELINES`: E060's `sam` runs
or E058's beside runs, D037/D039), `load` returns:
- the run (E051's `Run`: eligible contigs, lengths, samples, config), its candidate pool
  in pipeline order, and its marker table (contigs x families);
- v0's two feature blocks for the run's own depth table: z-scored log TNF / sqrt(136)
  (from E059's cached k-mer counts, checked equal to v0's) and 4 x z-scored log1p depth
  / sqrt(columns);
- truth: each eligible contig's genome copy (sample, genome) and the per-copy sizes.

`replay` runs a selector per sample on a pool, as the pipeline does (bins below
`min_bin_bp` dropped), and `score` scores a binning with the harness's evaluator (E054's
`headroom.score`: NC on all contigs, at >= 2 kb, pairs, MQ, purity, assigned).
`loss_classes` gives every reachable copy's E054 class under a binning (cached in
`scratch/E061/`).
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import json
import sys
import time
from collections import defaultdict
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import sparse

from binbench.datasets import load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.cluster import standardize
from binner.io import read_bins, read_depth
from binner.multisplit import pool_by_sample
from binner.select import DasToolParams, Selected, dastool

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRATCH = ROOT / "scratch" / "E061"
SITES = ("cami2-gastrointestinal", "cami2-oral", "cami2-skin")
BASELINES = {"sam": "E060-sam", "working": "E058-asm-em-beside"}
# Sites added later have their own `sam` run (D032's config on the `sam` depth): E064 marine.
SITE_LABELS = {("cami2-marine", "sam"): "E064-sam"}


def label(site: str, baseline: str) -> str:
    """The run label of a site's baseline (E060's `sam` runs, or a later site's own)."""
    return SITE_LABELS.get((site, baseline), BASELINES[baseline])
KMER4 = slice(32, 168)  # E059's `kmers` layout: 3-, 4-, 5-mers

_spec = importlib.util.spec_from_file_location(
    "e054_headroom", ROOT / "experiments" / "E054-taxonomy-headroom" / "headroom.py"
)
hr = importlib.util.module_from_spec(_spec)
sys.modules["e054_headroom"] = hr
_spec.loader.exec_module(hr)
d51 = hr.d51

# Logged runs record their config's path; D041 and D043 later changed configs/default.yaml.
# A record whose digest no longer matches its path is pointed at the kept copy with that
# digest (D032's configs/e053.yaml, D043's configs/e063.yaml), so E051's `Run` loads it.
_latest = d51.latest


def _latest_by_digest(ds_id: str, label: str):
    from binner.pipeline import Config

    rec = _latest(ds_id, label)
    if rec and Config.from_yaml(rec["config"]["path"]).digest() != rec["config"]["digest"]:
        for alt in ("configs/e053.yaml", "configs/e063.yaml"):
            if Config.from_yaml(alt).digest() == rec["config"]["digest"]:
                return rec | {"config": rec["config"] | {"path": alt}}
    return rec


d51.latest = _latest_by_digest

Selector = Callable[..., tuple[list[Selected], dict]]


def depth_path(record: dict) -> Path:
    """The local copy of a run's depth table (the run log names the VM's path)."""
    path = Path(record["depth_override"]["path"])
    if path.exists():
        return path
    site = record["dataset"]
    short = site.removeprefix("cami2-")
    short = {"gastrointestinal": "gi"}.get(short, short)
    for local in (ROOT / "data" / site / path.name, ROOT / "scratch" / "E060" / short / path.name):
        if local.exists():
            return local
    raise SystemExit(f"{record['run_id']}: no local copy of {path}")


def content_sha256(path: Path) -> str:
    """sha256 of a table's text (gzip headers carry a timestamp, so the files can differ)."""
    h = hashlib.sha256()
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


@dataclass
class Site:
    name: str
    ds: object
    run: object  # E051's Run
    pool: list
    counts: sparse.csr_matrix  # contigs x marker families (0/1 per contig and family)
    tnf: np.ndarray  # (n, 136) float32, v0's TNF block
    dep: np.ndarray  # (n, d) float32, v0's depth block (weight 4)
    truth: object
    split_truth: object
    origin: dict  # split-truth key -> (sample, genome)
    copy: np.ndarray  # copy index per eligible contig, -1 if unknown
    copies: list  # copy index -> (sample, genome)
    copy_bp: np.ndarray  # copy index -> the copy's size in truth (all contigs)

    @property
    def lengths(self) -> np.ndarray:
        return self.run.lengths

    @property
    def n_families(self) -> int:
        return self.counts.shape[1]


def load(site: str, baseline: str, features: bool = True) -> Site:
    t0 = time.perf_counter()
    ds = load_registry()[site]
    record = d51.latest(site, label(site, baseline))
    if record is None:
        raise SystemExit(f"{site}: no logged {label(site, baseline)} run")
    run = d51.Run(record)
    pool = run.pool()
    counts = d51.marker_counts(run)
    tnf = dep = np.zeros((len(run.ids), 0), dtype=np.float32)
    if features:
        prefix = ROOT / "scratch" / "E059" / site / "kmers"
        with open(f"{prefix}.ids.tsv") as fh:
            kmer_ids = [line.split("\t")[0] for line in fh]
        kmers = np.fromfile(f"{prefix}.u32", dtype="<u4").reshape(len(kmer_ids), 680)
        pos = {c: i for i, c in enumerate(kmer_ids)}
        kmers = kmers[np.array([pos[c] for c in run.ids])][:, KMER4].astype(np.float64) + 1.0
        logf = np.log((kmers / kmers.sum(axis=1, keepdims=True)).astype(np.float32))
        tnf = standardize(logf)
        tnf = (tnf / np.sqrt(tnf.shape[1])).astype(np.float32)
        depth = read_depth(depth_path(record)).rows(run.ids)
        d = standardize(np.log1p(depth))
        dep = (run.config.depth_weight * d / np.sqrt(d.shape[1])).astype(np.float32)
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    keys = [split_truth.contig_genome.get(c, UNKNOWN_GENOME) for c in run.ids]
    index: dict[str, int] = {}
    copy = np.array([-1 if k == UNKNOWN_GENOME else index.setdefault(k, len(index))
                     for k in keys], dtype=np.int64)  # fmt: skip
    copies = [None] * len(index)
    copy_bp = np.zeros(len(index))
    for k, i in index.items():
        copies[i] = origin[k]
        copy_bp[i] = split_truth.genome_size[k]
    took = time.perf_counter() - t0
    print(f"{site}: {label(site, baseline)} {record['run_id']}, {len(run.ids)} contigs, "
          f"{len(pool)} candidates, loaded in {took:.0f} s", flush=True)  # fmt: skip
    return Site(site, ds, run, pool, counts, tnf, dep, truth, split_truth, origin, copy,
                copies, copy_bp)  # fmt: skip


def replay(
    site: Site,
    pool: Sequence[tuple[str, np.ndarray]],
    selector: Selector = dastool,
    params: DasToolParams | None = None,
) -> tuple[dict, list[Selected]]:
    """Selection per sample, as the pipeline does: the binning and the kept bins."""
    run = site.run
    p = params or run.params()
    binning: dict[str, str] = {}
    kept: list[Selected] = []
    for part in pool_by_sample(pool, run.samples, len(run.sample_names)):
        chosen, _ = selector(part, site.counts, run.lengths, p)
        for s in chosen:
            if s.size < run.config.min_bin_bp:
                continue
            kept.append(s)
            label = f"bin_{len(kept):05d}"
            for i in s.contigs:
                binning[run.ids[i]] = label
    return binning, kept


def score(site: Site, binning: dict) -> tuple[dict, set]:
    """The harness's evaluator (E054's `headroom.score`): numbers and NC (sample, genome) pairs."""
    return hr.score(binning, site.truth, site.ds.protocol)


def reproduce(site: Site) -> dict:
    """Replay DAS Tool on the run's own pool: the bins must equal the run's."""
    binning, _ = replay(site, site.pool)
    logged = read_bins(site.run.dir / "bins.tsv")
    same = _partition(binning) == _partition(logged)
    numbers, _ = score(site, binning)
    if not same or numbers["nc"] != site.run.record["metrics"]["nc"]:
        raise SystemExit(f"{site.name}: replay differs from the logged run")
    return numbers


def _partition(binning: dict) -> set:
    groups = defaultdict(list)
    for contig, label in binning.items():
        groups[label].append(contig)
    return {tuple(sorted(v)) for v in groups.values()}


def composition(site: Site, members: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Copies present in a candidate and their bp in it (unknown contigs as copy -1)."""
    c = site.copy[members]
    bp = site.lengths[members].astype(np.float64)
    keys, inverse = np.unique(c, return_inverse=True)
    return keys, np.bincount(inverse, weights=bp)


def truth_quality(site: Site, members: np.ndarray) -> dict:
    """A candidate's majority copy, its completeness and contamination by bp (truth)."""
    keys, bp = composition(site, members)
    known = keys >= 0
    if not known.any():
        return {"copy": -1, "completeness": 0.0, "contamination": 1.0}
    j = np.flatnonzero(known)[np.argmax(bp[known])]
    return {"copy": int(keys[j]),
            "completeness": float(bp[j] / site.copy_bp[keys[j]]),
            "contamination": float(1.0 - bp[j] / bp.sum())}  # fmt: skip


def is_nc(q: dict) -> bool:
    return q["completeness"] > d51.NC_COMPLETENESS and q["contamination"] < d51.NC_CONTAMINATION


def family_counts(site: Site, members: np.ndarray) -> np.ndarray:
    return np.asarray(site.counts[members].sum(axis=0)).ravel().astype(np.int64)


def loss_classes(site: Site, binning: dict, tag: str) -> dict:
    """(sample, genome) -> E054 class under a binning ("NC" for its NC pairs); cached."""
    path = SCRATCH / site.name / f"classes-{tag}.json"
    run_id = site.run.record["run_id"]
    if path.exists():
        rows = json.loads(path.read_text())
        if rows["run"] == run_id:
            return {tuple(k.split("\t")): v for k, v in rows["classes"].items()}
    numbers, selected = score(site, binning)
    taxa = defaultdict(dict)
    with open(hr.TAXONOMY) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == site.name:
                taxa[rec["genome_id"]] = {"species": rec["species_taxid"],
                                          "genus": rec["genus_taxid"]}  # fmt: skip
    tnf = site.tnf if site.tnf.shape[1] else None
    if tnf is None:
        raise SystemExit("loss classes need the TNF block (load with features=True)")
    key_of = np.array([site.split_truth.contig_genome.get(c, UNKNOWN_GENOME)
                       for c in site.run.ids])  # fmt: skip

    def profiles(_ds, _run, _split_truth, origin_, wanted):
        """E051's TNF centres and spreads, from the TNF block (unscaled to z-scores)."""
        z = tnf * np.sqrt(tnf.shape[1])
        out = {}
        for key in {k for k, p in origin_.items() if p in wanted}:
            m = key_of == key
            w = site.lengths[m].astype(np.float64)
            centre = np.average(z[m], axis=0, weights=w)
            spread = float(np.average(np.linalg.norm(z[m] - centre, axis=1), weights=w))
            out[origin_[key]] = (centre, spread)
        return out

    d51.tnf_profiles = profiles
    missed, _, _ = hr.loss_classes(site.ds, site.run, site.pool, selected, site.truth,
                                   site.split_truth, site.origin, taxa)  # fmt: skip
    classes = {p: "NC" for p in selected} | missed
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = {"\t".join(k): v for k, v in classes.items()}
    path.write_text(json.dumps({"run": run_id, "nc": numbers["nc"], "classes": rows}))
    return classes
