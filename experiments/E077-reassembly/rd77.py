"""E077 iteration 3: a within-bin redundancy purge (RD), as haplotig purging in diploid assembly.

Within each per-sample bin, contigs in order of length (longest first, ties by id); a contig is
dropped if at least 80% of its length is covered by minimap2 (`-x asm10`, each pair once) blocks
of at least 95% identity to longer contigs of the bin that are kept.

Usage: python rd77.py BINS_TSV CONTIGS_FASTA OUT_BINS_TSV [THREADS]
Writes OUT_BINS_TSV (the binning without the dropped contigs; binbench reads it) and
OUT_BINS_TSV.json (counts and bp dropped per bin). minimap2 is the default environment's.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from reasm77 import fasta, read_bins  # noqa: E402

COVER, IDENTITY = 0.8, 0.95
MINIMAP2 = str(Path(sys.executable).parent / "minimap2")


def union(iv: list[tuple[int, int]]) -> int:
    total, end = 0, -1
    for a, b in sorted(iv):
        if b > end:
            total += b - max(a, end)
            end = b
    return total


def purge(item: tuple[str, list[tuple[str, str]]]) -> tuple[str, list[str]]:
    label, contigs = item
    if len(contigs) < 2:
        return label, []
    order = sorted(contigs, key=lambda c: (-len(c[1]), c[0]))
    rank = {c: i for i, (c, _) in enumerate(order)}
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fh:
        for c, s in order:
            fh.write(f">{c}\n{s}\n")
        path = fh.name
    res = subprocess.run([MINIMAP2, "-x", "asm10", "-X", "-t", "1", path, path],
                         capture_output=True, text=True, check=True)  # fmt: skip
    os.unlink(path)
    cover: dict[tuple[str, str], list] = defaultdict(list)  # (shorter, longer) -> intervals
    for line in res.stdout.splitlines():
        f = line.split("\t")
        q, qs, qe, t, ts, te = f[0], int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8])
        if int(f[10]) == 0 or int(f[9]) / int(f[10]) < IDENTITY:
            continue
        if rank[q] > rank[t]:  # q is the shorter one
            cover[(q, t)].append((qs, qe))
        else:
            cover[(t, q)].append((ts, te))
    by_short: dict[str, dict[str, list]] = defaultdict(dict)
    for (s, lg), iv in cover.items():
        by_short[s][lg] = iv
    kept: set[str] = set()
    dropped = []
    for c, s in order:
        iv = [x for lg, ivs in by_short.get(c, {}).items() if lg in kept for x in ivs]
        if iv and union(iv) >= COVER * len(s):
            dropped.append(c)
        else:
            kept.add(c)
    return label, dropped


def main(bins_tsv: str, contigs: str, out: str, threads: str = "4") -> None:
    t0 = time.time()
    label_of = read_bins(bins_tsv)
    members: dict[str, list] = defaultdict(list)
    for c, s in fasta(contigs):
        if c in label_of:
            members[label_of[c]].append((c, s))
    t1 = time.time()
    dropped: dict[str, list[str]] = {}
    with ProcessPoolExecutor(int(threads)) as pool:
        for label, d in pool.map(purge, members.items(), chunksize=4):
            dropped[label] = d
    gone = {c for d in dropped.values() for c in d}
    length = {c: len(s) for cs in members.values() for c, s in cs}
    with open(bins_tsv) as fi, open(out, "w") as fo:
        fo.write(fi.readline())
        for line in fi:
            if line.split("\t", 1)[0] not in gone:
                fo.write(line)
    record = {
        "bins": len(members), "contigs_dropped": len(gone),
        "bp_dropped": sum(length[c] for c in gone), "bp_binned": sum(length.values()),
        "bins_changed": sum(1 for d in dropped.values() if d),
        "seconds_read": round(t1 - t0), "seconds_purge": round(time.time() - t1),
        "per_bin": {k: [len(v), sum(length[c] for c in v)] for k, v in dropped.items() if v},
    }  # fmt: skip
    json.dump(record, open(out + ".json", "w"), indent=1)
    print(json.dumps({k: v for k, v in record.items() if k != "per_bin"}))


if __name__ == "__main__":
    main(*sys.argv[1:])
