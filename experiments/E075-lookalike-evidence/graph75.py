"""E075 E-G: each sample's MEGAHIT k141 assembly graph, rebuilt from its final contigs.

Usage:
  python graph75.py build SITE            # writes scratch/e075/graph-SITE.npz
  python graph75.py check FASTA FASTG     # compare with megahit_toolkit contig2fastg 141

MEGAHIT's final contigs are unitigs: where two follow each other in the k141 graph, the last
141 bases of one equal the first 141 of the next, on either strand (they share a whole k-mer).
`contig2fastg 141` lists exactly these joins; this script finds them with a hash of every
contig's oriented end 141-mers within each sample (samples are assembled alone, so no edge
crosses samples). On Oral real's sample S6 it finds the same 6,560 joins as contig2fastg
(MEGAHIT 1.2.10's toolkit), and no other.

Output: `names` (every contig of the site, in FASTA order), `lengths`, and `edges` (an
undirected list of contig index pairs, one row per join, self-joins dropped).
"""

from __future__ import annotations

import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / "scratch" / "e075"
SITES = {"oral": ROOT / "data/cami2-oral-megahit/contigs.fna.gz",
         "cohort": ROOT / "scratch/e070/contigs.fna.gz"}  # fmt: skip
K1 = 141
_RC = str.maketrans("ACGTacgtN", "TGCAtgcaN")


def rc(s: str) -> str:
    return s.translate(_RC)[::-1]


def records(path: Path):
    opener = gzip.open if str(path).endswith(".gz") else open
    name, parts = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def joins(seqs: list[str]) -> set[tuple[int, int]]:
    """Undirected joins among one sample's contigs (indices into `seqs`)."""
    # An oriented contig (i, +) ends with s[-K1:]; (i, -) ends with rc(s[:K1]).
    # It is followed by an oriented contig that starts with that 141-mer: (j, +) starts with
    # s_j[:K1], (j, -) starts with rc(s_j[-K1:]).
    starts: dict[str, list[int]] = defaultdict(list)
    for j, s in enumerate(seqs):
        if len(s) <= K1:
            continue
        starts[s[:K1].upper()].append(j)
        starts[rc(s[-K1:]).upper()].append(j)
    out = set()
    for i, s in enumerate(seqs):
        if len(s) <= K1:
            continue
        for end in (s[-K1:].upper(), rc(s[:K1]).upper()):
            for j in starts.get(end, ()):
                if j != i:
                    out.add((min(i, j), max(i, j)))
    return out


def build(site: str) -> None:
    names, lengths, edges = [], [], []
    cur, seqs, base = None, [], 0

    def flush():
        nonlocal base
        for a, b in joins(seqs):
            edges.append((base + a, base + b))
        base += len(seqs)

    for name, seq in records(SITES[site]):
        sample = name.split("C", 1)[0]
        if sample != cur:
            if cur is not None:
                flush()
                print(f"{cur}: {len(seqs)} contigs, {len(edges)} joins so far", flush=True)
            cur, seqs = sample, []
        seqs.append(seq)
        names.append(name)
        lengths.append(len(seq))
    flush()
    print(f"{cur}: {len(seqs)} contigs, {len(edges)} joins in all", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT / f"graph-{site}.npz", names=np.array(names), lengths=np.array(lengths),
                        edges=np.array(edges, dtype=np.int64).reshape(-1, 2))  # fmt: skip


def check(fasta: str, fastg: str) -> None:
    """Joins found here against contig2fastg's on one sample (NODE_i is the i-th record)."""
    seqs = [s for _, s in records(Path(fasta))]
    ours = joins(seqs)
    theirs = set()
    with open(fastg) as fh:
        for line in fh:
            if not line.startswith(">") or ":" not in line:
                continue
            head, tail = line[1:].rstrip(";\n").split(":")
            a = int(head.split("_")[1]) - 1
            for t in tail.split(","):
                b = int(t.split("_")[1]) - 1
                if a != b:
                    theirs.add((min(a, b), max(a, b)))
    print(f"ours {len(ours)}, contig2fastg {len(theirs)}, shared {len(ours & theirs)}")


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(sys.argv[2])
    else:
        check(sys.argv[2], sys.argv[3])
