"""E076: within-sample redundancy of unbinned contigs against each bin (label-free).

A contig of a bin's own genome holds a part the bin lacks, so it should not align to the bin's
own contigs. One that does is another strain's copy of a region the bin already has, or a
repeat: adding it duplicates genes (what CheckM2 calls contamination) and, with sister strains
in the sample, adds the wrong genome. For each sample, its unbinned contigs of at least 1 kb
are aligned (minimap2 asm20, base-level) to all of the sample's binned contigs of at least
1 kb; for every (unbinned contig, bin) pair with a hit: `self_cov`, the share of the contig
covered by blocks on the bin's contigs (identity >= 0.9, block >= 300 bp), and `self_ident`,
the best block identity.

Usage: python self76.py SITE   (writes scratch/e076/self-SITE/ and scratch/e076/self76-SITE.npz)
"""

from __future__ import annotations

import gzip
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402

MM2 = L.ROOT / ".pixi/envs/assembly/bin/minimap2"
MIN_PIECE_BP = 100_000


def main(site: str) -> None:
    out_dir = L.ROOT / "scratch" / "e076" / f"self-{site}"
    out_dir.mkdir(parents=True, exist_ok=True)
    run = L.load(site)
    keys = [k for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_PIECE_BP]
    owner = {}
    for k in keys:
        for i in run.pieces[k]:
            owner[str(run.ids[i])] = f"{k[0]}|{k[1]}"
    binned = set()
    for v in run.pieces.values():
        binned.update(str(run.ids[i]) for i in v)
    unb = {str(c) for c in run.ids} - binned
    samples = run.sample_names
    if not all((out_dir / f"t-{s}.fa").exists() for s in samples):
        t0 = time.time()
        tf = {s: open(out_dir / f"t-{s}.fa", "w") for s in samples}
        qf = {s: open(out_dir / f"q-{s}.fa", "w") for s in samples}
        name, seq = None, []

        def flush():
            if name is None:
                return
            s = L.sample_of(name)
            if name in owner:
                tf[s].write(f">{name}\n{''.join(seq)}\n")
            elif name in unb:
                qf[s].write(f">{name}\n{''.join(seq)}\n")

        with gzip.open(L.SITES[site]["contigs"], "rt") as fh:
            for line in fh:
                if line[0] == ">":
                    flush()
                    name, seq = line[1:].split()[0], []
                else:
                    seq.append(line.strip())
        flush()
        for f in list(tf.values()) + list(qf.values()):
            f.close()
        print(f"fasta written in {time.time() - t0:.0f} s", flush=True)
    for s in samples:
        paf = out_dir / f"hits-{s}.paf"
        if paf.exists():
            continue
        t0 = time.time()
        cmd = (f"set -o pipefail; {MM2} -x asm20 -c --secondary=no -t 6 {out_dir / f't-{s}.fa'} "
               f"{out_dir / f'q-{s}.fa'} | awk -F'\\t' '$11 >= 300 && $10 / $11 >= 0.9' > {paf}.tmp "
               f"&& mv {paf}.tmp {paf}")  # fmt: skip
        subprocess.run(cmd, shell=True, check=True, stderr=subprocess.DEVNULL, executable="/bin/bash")
        print(f"{s}: aligned in {time.time() - t0:.0f} s", flush=True)
    cov = defaultdict(int)
    best = defaultdict(float)
    qlen = {}
    for s in samples:
        with open(out_dir / f"hits-{s}.paf") as fh:
            for line in fh:
                f = line.split("\t")
                p = owner.get(f[5])
                if p is None:
                    continue
                key = (f[0], p)
                qlen[f[0]] = int(f[1])
                cov[key] += int(f[3]) - int(f[2])
                best[key] = max(best[key], int(f[9]) / int(f[10]))
    ks = list(cov)
    np.savez(L.ROOT / "scratch" / "e076" / f"self76-{site}.npz", contig=np.array([a for a, _ in ks]),
             piece=np.array([b for _, b in ks]),
             self_cov=np.array([min(1.0, cov[k] / qlen[k[0]]) for k in ks]),
             self_ident=np.array([best[k] for k in ks]))  # fmt: skip
    print(f"{site}: {len(ks)} redundant pairs over {len({a for a, _ in ks})} unbinned contigs", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
