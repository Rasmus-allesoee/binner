"""E065: loading whole multi-split sites (every contig, every length) and real coverage.

Truth is used here only, on dev sites, to diagnose and to score. Nothing in this folder
feeds `src/binner`.

`load(site)` reads a site's contigs, truth and `sam` depth table once and in step: the
three files list the same contigs in the same order (checked). It returns a `Site`:
- `ids`, `length` (int32), `sample` (code into `sample_names`), `genome` (code into
  `genome_names`, -1 unknown), `copy` (code per sample-genome pair, -1 unknown);
- `seq` (uint8 base codes: 0-3 for A, C, G, T, 4 for anything else) and `start`, each
  contig's offset in it;
- `depth` (n, 20) float32: ten plain and ten per-assembly EM columns (D039).

`copies(site)` gives, per copy (one genome in one sample): its size (assembled bp), its bp
in contigs >= 500 bp and >= 1 kb, its reach class (E064's `losses.py` rules) and its *real
coverage*. A gold-standard assembly holds only the read-covered part of a genome, cut where
coverage ends. With fragments of F bp (270 here; each pair's two 150 bp reads overlap) at
fragment coverage a, the mean contig is F (exp(a) - 1) / a long (Lander and Waterman 1988)
and a share 1 - exp(-a) of the genome is covered. Solving the first for a, from a copy's bp
and number of contigs, needs no read mapping. (A first version used the depth of the copy's
contigs. It overstates coverage for near-identical strains, whose reads are shared.) Repeats
and draft genomes also cut contigs, so a is a lower bound at high coverage, where the covered
share is near 1 anyway. `diagnose_marine.py` checks it against marine's reference genomes.
"""

from __future__ import annotations

import gzip
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCRATCH = ROOT / "scratch" / "E065"
SEPARATOR = "C"
FLOOR_BP = 200_000
READ, FRAGMENT = 150, 270  # CAMI II: 2 x 150 bp reads on fragments of 270 +- 27 bp
CLASSES = ("reachable from 1 kb", "reachable from 500 bp", "sub-500 bp contigs", "under 200 kb")
BANDS = ((150, 300), (300, 500), (500, 1000), (1000, 2500), (2500, 5000), (5000, 10**9))
BAND_NAMES = ("150-299", "300-499", "500-999", "1-2.5 kb", "2.5-5 kb", ">=5 kb")

sys.path.insert(0, str(ROOT / "src"))

from binbench.datasets import load_registry  # noqa: E402

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _i
for _i, _b in enumerate(b"acgt"):
    _CODE[_b] = _i


@dataclass
class Site:
    name: str
    ds: object
    ids: list
    length: np.ndarray
    sample: np.ndarray
    sample_names: list
    genome: np.ndarray
    genome_names: list
    copy: np.ndarray
    copy_sample: np.ndarray
    copy_genome: np.ndarray
    depth: np.ndarray
    depth_names: list
    seq: np.ndarray | None
    start: np.ndarray

    @property
    def n(self) -> int:
        return len(self.ids)

    def band(self) -> np.ndarray:
        out = np.zeros(self.n, dtype=np.int8)
        for b, (lo, _) in enumerate(BANDS):
            out[self.length >= lo] = b
        return out


def _lines(path: Path):
    """Text blocks of whole lines from a plain or gzipped file (gzip in its own process)."""
    if str(path).endswith(".gz"):
        proc = subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE)
        fh = proc.stdout
    else:
        proc, fh = None, open(path, "rb")  # noqa: SIM115 (closed below)
    rest = b""
    while True:
        block = fh.read(1 << 25)
        if not block:
            break
        block = rest + block
        cut = block.rfind(b"\n") + 1
        rest = block[cut:]
        if cut:
            yield block[:cut]
    if rest:
        yield rest + b"\n"
    fh.close()
    if proc is not None and proc.wait():
        raise RuntimeError(f"gzip failed on {path}")


def read_sequences(path: Path) -> tuple[list, np.ndarray, np.ndarray]:
    """(ids, base codes of every contig joined, offsets of length n + 1)."""
    ids: list[str] = []
    parts, sizes, size = [], [], 0
    for block in _lines(path):
        raw = np.frombuffer(block, dtype=np.uint8)
        nl = np.flatnonzero(raw == 10)
        begin = np.concatenate([[0], nl[:-1] + 1])
        header = raw[begin] == 62  # '>'
        keep = raw != 10
        for b, e in zip(begin[header].tolist(), nl[header].tolist(), strict=True):
            ids.append(block[b + 1 : e].split()[0].decode())
            keep[b:e] = False
        # bases before each header belong to the contig open at that point
        bases = np.cumsum(keep)
        before = np.concatenate([[0], bases])[begin[header]] + size
        sizes.append(before)
        size += int(bases[-1])
        parts.append(_CODE[raw[keep]])
    start = np.concatenate([*sizes, [size]]).astype(np.int64)
    return ids, np.concatenate(parts), start


def read_table(path: Path, n: int) -> tuple[list, list, np.ndarray]:
    """(ids, column names, float32 values) of a depth TSV with n rows."""
    ids: list[str] = []
    names, values, row = None, None, 0
    for block in _lines(path):
        if names is None:
            head, block = block.split(b"\n", 1)
            names = head.decode().split("\t")[1:]
            values = np.empty((n, len(names)), dtype=np.float32)
        lines = block.split(b"\n")[:-1]
        pairs = [line.split(b"\t", 1) for line in lines]
        ids.extend(p[0].decode() for p in pairs)
        got = np.fromstring(b"\t".join(p[1] for p in pairs), dtype=np.float64, sep="\t")
        got = got.reshape(len(lines), len(names))
        values[row : row + len(lines)] = got
        row += len(lines)
    if row != n:
        raise ValueError(f"{path}: {row} rows, expected {n}")
    return ids, names, values


def load(name: str, sequences: bool = True, depth: Path | None = None) -> Site:
    t0 = time.perf_counter()
    ds = load_registry()[name]
    ids, genome_of, length = [], [], []
    opener = gzip.open if str(ds.path("truth")).endswith(".gz") else open
    with opener(ds.path("truth"), "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        if head != ["contig_id", "genome_id", "length"]:
            raise ValueError(f"{name}: unexpected truth header {head}")
        for line in fh:
            c, g, n = line.rstrip("\n").split("\t")
            ids.append(c)
            genome_of.append(g)
            length.append(int(n))
    length = np.array(length, dtype=np.int32)
    names: dict[str, int] = {}
    genome = np.array([names.setdefault(g, len(names)) if g else -1 for g in genome_of])
    samples: dict[str, int] = {}
    sample = np.array([samples.setdefault(c.split(SEPARATOR, 1)[0], len(samples)) for c in ids])
    key = np.where(genome >= 0, sample.astype(np.int64) * len(names) + genome, -1)
    uniq, inv = np.unique(key, return_inverse=True)
    shift = 1 if uniq[0] == -1 else 0
    copy = inv.astype(np.int64) - shift
    uniq = uniq[shift:]
    path = depth or ds.path("depth_sam" if "depth_sam" in ds.files else "depth")
    dep_ids, dep_names, table = read_table(Path(path), len(ids))
    if dep_ids != ids:
        raise ValueError(f"{name}: depth rows are not in truth's order")
    seq, start = None, np.concatenate([[0], np.cumsum(length, dtype=np.int64)])
    if sequences:
        seq_ids, seq, start = read_sequences(Path(ds.path("contigs")))
        if seq_ids != ids or not np.array_equal(np.diff(start), length):
            raise ValueError(f"{name}: contigs are not in truth's order, or lengths differ")
    print(f"{name}: {len(ids)} contigs, {length.sum(dtype=np.int64) / 1e9:.2f} Gbp, "
          f"{len(names)} genomes, {len(uniq)} copies, loaded in "
          f"{time.perf_counter() - t0:.0f} s", flush=True)  # fmt: skip
    return Site(name, ds, ids, length, sample.astype(np.int32), list(samples),
                genome.astype(np.int32), list(names), copy, (uniq // len(names)).astype(np.int32),
                (uniq % len(names)).astype(np.int32), table, dep_names, seq, start)  # fmt: skip


def fragment_coverage(mean_contig: np.ndarray) -> np.ndarray:
    """a with F (exp(a) - 1) / a = mean contig length, by bisection; 0 at or below F."""
    target = np.asarray(mean_contig, dtype=np.float64) / FRAGMENT
    lo, hi = np.zeros(len(target)), np.full(len(target), 40.0)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        low = np.expm1(mid) / np.maximum(mid, 1e-12) < target
        lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
    return np.where(target > 1, lo, 0.0)


def copies(s: Site) -> dict:
    k = len(s.copy_sample)
    ok = s.copy >= 0
    at, n = s.copy[ok], s.length[ok].astype(np.float64)

    def total(w):
        return np.bincount(at, w, k)

    size = total(n)
    count = total(np.ones(len(n)))
    a = fragment_coverage(size / count)
    b500, b1k = total(n * (n >= 500)), total(n * (n >= 1000))
    cls = np.full(k, 2)
    cls[(b500 > 0.9 * size) & (b500 >= FLOOR_BP)] = 1
    cls[size < FLOOR_BP] = 3
    cls[(b1k > 0.9 * size) & (b1k >= FLOOR_BP)] = 0
    out = {"size": size, "bp500": b500, "bp1k": b1k, "contigs": count, "class": cls}
    return out | {"coverage": a * 2 * READ / FRAGMENT, "covered": 1 - np.exp(-a)}
