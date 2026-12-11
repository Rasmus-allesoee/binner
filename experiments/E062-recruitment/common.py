"""E062: shared loading and scoring for the recruitment experiment.

Truth is used here only, on dev sites, to diagnose and to score. Nothing in this folder
feeds `src/binner`, and the recruiters themselves (`recruit.py`) read no truth.

`load(site)` returns a `Universe` for one multi-split dev site and its `sam` run (E060,
D039; E061's `label(site, "sam")`): every contig of at least 500 bp of the run's samples,
the run's eligible contigs (>= 1 kb) first in the run's order, then the 500-999 bp
contigs in FASTA order. Per contig:
- id, length, sample index (the run's), whether it is eligible (in the run);
- canonical 4-mer counts (E059's cached counts for eligible contigs, E062's `seqtools
  kmers` for 500-999 bp; both checked equal to `binner.features.kmer_counts`);
- the run's depth table row (the `sam` table: 10 plain columns, then 10 asm-em columns);
- the bin of the run's `bins.tsv` (-1 if unbinned), and each bin's sample;
- truth: its genome copy (split truth: one copy per sample and genome; -1 if none), the
  genome, and the genome's species and genus taxids (E054's genome-taxonomy table).

The arrays are cached in `scratch/E062/<site>/universe-<run id>.npz`. `score` is the
harness's evaluator (E054's `headroom.score`); `nc_bins` lists the NC bins and their
copies; `best_bin` maps each copy to its largest bin (E059's oracle rule).
"""

from __future__ import annotations

import csv
import importlib.util
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRATCH = ROOT / "scratch" / "E062"
SITES = ("cami2-gastrointestinal", "cami2-oral", "cami2-skin")
DESIGN = ("cami2-gastrointestinal", "cami2-oral")  # operating points are chosen here
HOLDOUT = "cami2-skin"
MIN_LENGTH = 500
BANDS = ((500, 750), (750, 1000), (1000, 1500), (1500, 2500), (2500, 5000), (5000, 10**12))
BAND_NAMES = ("0.5-0.75 kb", "0.75-1 kb", "1-1.5 kb", "1.5-2.5 kb", "2.5-5 kb", ">=5 kb")

_spec = importlib.util.spec_from_file_location(
    "e061_common", ROOT / "experiments" / "E061-selection-surgery" / "common.py"
)
c61 = importlib.util.module_from_spec(_spec)
sys.modules["e061_common"] = c61
_spec.loader.exec_module(c61)
hr, d51 = c61.hr, c61.d51

from binbench.datasets import load_registry  # noqa: E402
from binbench.truth import UNKNOWN_GENOME, load_truth  # noqa: E402
from binner.io import read_bins, read_depth  # noqa: E402


@dataclass
class Universe:
    name: str
    ds: object
    run: object  # E051's Run
    record: dict
    ids: list
    lengths: np.ndarray  # int64
    sample: np.ndarray  # int64, the run's sample index
    eligible: np.ndarray  # bool: in the run (>= 1 kb)
    kmer4: np.ndarray  # (n, 136) float32 counts
    depth: np.ndarray  # (n, d) float32, the run's depth table
    depth_names: list
    bin: np.ndarray  # int64 bin index per contig, -1 unbinned
    bin_names: list
    bin_sample: np.ndarray  # int64 per bin
    copy: np.ndarray  # int64 copy index, -1 unknown
    copy_key: list  # copy index -> split-truth key
    copy_origin: list  # copy index -> (sample name, genome)
    copy_bp: np.ndarray  # copy index -> size in truth (every contig)
    genome: np.ndarray  # str per contig (UNKNOWN_GENOME if none)
    species: np.ndarray  # int64 per contig, -1 unknown
    genus: np.ndarray  # int64 per contig, -1 unknown
    truth: object
    split_truth: object

    @property
    def n(self) -> int:
        return len(self.ids)

    def band(self) -> np.ndarray:
        out = np.zeros(self.n, dtype=np.int64)
        for b, (lo, _) in enumerate(BANDS):
            out[self.lengths >= lo] = b
        return out

    def binning(self, extra: dict | None = None) -> dict:
        """The run's binning (contig id -> bin name), plus recruits {row: bin index}."""
        out = {self.ids[i]: self.bin_names[b] for i, b in enumerate(self.bin) if b >= 0}
        for i, b in (extra or {}).items():
            out[self.ids[i]] = self.bin_names[b]
        return out


def _taxa(site: str) -> dict:
    taxa = {}
    with open(hr.TAXONOMY) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["site"] == site:
                taxa[rec["genome_id"]] = (int(rec["species_taxid"] or -1),
                                          int(rec["genus_taxid"] or -1))  # fmt: skip
    return taxa


def load(site: str) -> Universe:
    t0 = time.perf_counter()
    ds = load_registry()[site]
    record = d51.latest(site, c61.label(site, "sam"))
    run = d51.Run(record)
    run_id = record["run_id"]
    cache = SCRATCH / site / f"universe-{run_id}.npz"
    sample_names = run.sample_names
    if cache.exists():
        z = np.load(cache, allow_pickle=False)
        ids = [str(c) for c in z["ids"]]
        lengths, sample, eligible = z["lengths"], z["sample"], z["eligible"]
        kmer4, depth = z["kmer4"], z["depth"]
        depth_names = [str(c) for c in z["depth_names"]]
    else:
        # Eligible contigs: the run's order, E059's cached counts (3-, 4-, 5-mers).
        prefix = ROOT / "scratch" / "E059" / site / "kmers"
        with open(f"{prefix}.ids.tsv") as fh:
            kmer_ids = [line.split("\t")[0] for line in fh]
        pos = {c: i for i, c in enumerate(kmer_ids)}
        k59 = np.fromfile(f"{prefix}.u32", dtype="<u4").reshape(len(kmer_ids), 680)
        k_el = k59[np.array([pos[c] for c in run.ids])][:, c61.KMER4].astype(np.float32)
        del k59
        # 500-999 bp contigs: E062's counts (4-mers, then 5-mers), FASTA order.
        prefix = SCRATCH / site / "kmers500"
        with open(f"{prefix}.ids.tsv") as fh:
            short = [line.rstrip("\n").split("\t") for line in fh]
        k_sh = np.fromfile(f"{prefix}.u16", dtype="<u2").reshape(len(short), 648)[:, :136]
        name_index = {s: i for i, s in enumerate(sample_names)}
        keep = [i for i, (c, _) in enumerate(short) if c.split(d51.SEPARATOR, 1)[0] in name_index]
        ids = list(run.ids) + [short[i][0] for i in keep]
        lengths = np.concatenate([run.lengths.astype(np.int64),
                                  np.array([int(short[i][1]) for i in keep], dtype=np.int64)])  # fmt: skip
        sample = np.concatenate([run.samples.astype(np.int64),
                                 np.array([name_index[short[i][0].split(d51.SEPARATOR, 1)[0]]
                                           for i in keep], dtype=np.int64)])  # fmt: skip
        eligible = np.zeros(len(ids), dtype=bool)
        eligible[: len(run.ids)] = True
        kmer4 = np.vstack([k_el, k_sh[np.array(keep)].astype(np.float32)])
        table = read_depth(c61.depth_path(record))
        depth = table.rows(ids).astype(np.float32)
        depth_names = list(table.samples)
        del table
        cache.parent.mkdir(parents=True, exist_ok=True)
        np.savez(cache, ids=np.array(ids), lengths=lengths, sample=sample, eligible=eligible,
                 kmer4=kmer4, depth=depth, depth_names=np.array(depth_names))  # fmt: skip
    # Bins of the run.
    bins = read_bins(run.dir / "bins.tsv")
    bin_names = sorted(set(bins.values()))
    bin_index = {b: i for i, b in enumerate(bin_names)}
    row = {c: i for i, c in enumerate(ids)}
    bin_of = np.full(len(ids), -1, dtype=np.int64)
    for c, b in bins.items():
        bin_of[row[c]] = bin_index[b]
    bin_sample = np.full(len(bin_names), -1, dtype=np.int64)
    bin_sample[bin_of[bin_of >= 0]] = sample[bin_of >= 0]
    # Truth.
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    keys = [split_truth.contig_genome.get(c, UNKNOWN_GENOME) for c in ids]
    index: dict[str, int] = {}
    copy = np.array([-1 if k == UNKNOWN_GENOME else index.setdefault(k, len(index))
                     for k in keys], dtype=np.int64)  # fmt: skip
    copy_key = [None] * len(index)
    copy_origin = [None] * len(index)
    copy_bp = np.zeros(len(index))
    for k, i in index.items():
        copy_key[i] = k
        copy_origin[i] = origin[k]
        copy_bp[i] = split_truth.genome_size[k]
    genome = np.array([UNKNOWN_GENOME if c < 0 else copy_origin[c][1] for c in copy])
    taxa = _taxa(site)
    species = np.array([taxa.get(g, (-1, -1))[0] for g in genome], dtype=np.int64)
    genus = np.array([taxa.get(g, (-1, -1))[1] for g in genome], dtype=np.int64)
    print(f"{site}: {c61.label(site, 'sam')} {run_id}, {len(ids)} contigs >= {MIN_LENGTH} bp "
          f"({int(eligible.sum())} eligible), {len(bin_names)} bins, "
          f"loaded in {time.perf_counter() - t0:.0f} s", flush=True)  # fmt: skip
    return Universe(site, ds, run, record, ids, lengths, sample, eligible, kmer4, depth,
                    depth_names, bin_of, bin_names, bin_sample, copy, copy_key, copy_origin,
                    copy_bp, genome, species, genus, truth, split_truth)  # fmt: skip


def score(u: Universe, binning: dict) -> tuple[dict, set]:
    """The harness's evaluator: numbers and NC (sample, genome) pairs."""
    return hr.score(binning, u.truth, u.ds.protocol)


def bin_majority(u: Universe) -> tuple[np.ndarray, np.ndarray]:
    """Each bin's majority copy by bp (-1 if none) and that copy's bp in the bin."""
    major = np.full(len(u.bin_names), -1, dtype=np.int64)
    major_bp = np.zeros(len(u.bin_names))
    bp = defaultdict(Counter)
    for i in np.flatnonzero((u.bin >= 0) & (u.copy >= 0)):
        bp[u.bin[i]][u.copy[i]] += u.lengths[i]
    for b, counts in bp.items():
        major[b], major_bp[b] = counts.most_common(1)[0]
    return major, major_bp


def best_bin(u: Universe) -> dict:
    """copy -> its largest bin among bins whose majority it is (E059's oracle rule)."""
    major, major_bp = bin_majority(u)
    out: dict[int, tuple[int, float]] = {}
    for b, c in enumerate(major):
        if c >= 0 and (c not in out or major_bp[b] > out[c][1]):
            out[c] = (b, major_bp[b])
    return {c: b for c, (b, _) in out.items()}


def relation(u: Universe, i: np.ndarray, j_genome: np.ndarray) -> np.ndarray:
    """How contig rows i relate to genomes (by species/genus of a representative row).

    `j_genome` gives, per i, a row index of a contig of the other genome (-1 if none).
    Returns codes: 0 same genome, 1 same species (strain), 2 same genus, 3 more distant,
    4 unknown (either side without a genome or taxonomy).
    """
    out = np.full(len(i), 4, dtype=np.int64)
    ok = (j_genome >= 0) & (u.copy[i] >= 0)
    a, b = i[ok], j_genome[ok]
    code = np.full(len(a), 3, dtype=np.int64)
    code[(u.genus[a] >= 0) & (u.genus[a] == u.genus[b])] = 2
    code[(u.species[a] >= 0) & (u.species[a] == u.species[b])] = 1
    code[u.genome[a] == u.genome[b]] = 0
    out[ok] = code
    return out


def component_majority(u: Universe, members: list) -> np.ndarray:
    """Majority copy (by bp) of each member set; -1 if none known."""
    out = np.full(len(members), -1, dtype=np.int64)
    for k, m in enumerate(members):
        c = u.copy[m]
        known = c >= 0
        if known.any():
            keys, inv = np.unique(c[known], return_inverse=True)
            out[k] = keys[np.argmax(np.bincount(inv, weights=u.lengths[m][known].astype(float)))]
    return out


def component_purity(u: Universe, m: np.ndarray) -> float:
    """bp share of a member set's majority copy (unknown contigs count as impure)."""
    c = u.copy[m]
    known = c >= 0
    if not known.any():
        return 0.0
    keys, inv = np.unique(c[known], return_inverse=True)
    return float(np.bincount(inv, weights=u.lengths[m][known].astype(float)).max()
                 / u.lengths[m].sum())  # fmt: skip
