"""E062: a bank of sub-fragments of v0's binned contigs (truth-free).

For every binned contig, `per_contig` fragments: a length drawn log-uniformly from
[500, min(2,500, contig length - 1)] and a uniform start. Their canonical 4-mer counts come
from the sequence (`seqtools fragments`). Depth is not measured per fragment; `simulate`
draws it from the parent's depth with the likelihood recruiter's noise model at the
fragment's length (`recruit.Noise`: a contig scale and negative-binomial reads), so a
fragment carries the parent's evidence thinned to its length.

Uses: the leave-one-bin-out calibration of bands below 1 kb (R1), and the dynamic views
the learned arm (R2) trains on.

Usage: pixi run python experiments/E062-recruitment/fragments.py [site ...]
Output: scratch/E062/<site>/fragments-<run id>.npz (parent row, start, length, kmer4).
"""

from __future__ import annotations

import dataclasses
import subprocess
import sys

import numpy as np

from common import ROOT, SCRATCH, SITES, load

TOOL = ROOT / "scratch" / "E062" / "target" / "release" / "seqtools"


def bank_path(u, tag: str = ""):
    return SCRATCH / u.name / f"fragments{tag}-{u.record['run_id']}.npz"


def build(u, per_contig: int = 2, seed: int = 0, rows: np.ndarray | None = None,
          tag: str = "") -> dict:  # fmt: skip
    """The bank for the binned contigs (or `rows`, cached under `tag`)."""
    path = bank_path(u, tag)
    if path.exists():
        return dict(np.load(path))
    rng = np.random.default_rng(seed)
    rows = np.flatnonzero(u.bin >= 0) if rows is None else rows
    parents = np.repeat(rows, per_contig)
    lmax = np.minimum(2500, u.lengths[parents] - 1)
    length = np.exp(rng.uniform(np.log(500), np.log(lmax))).astype(np.int64)
    start = (rng.uniform(0, 1, len(parents)) * (u.lengths[parents] - length + 1)).astype(np.int64)
    listing = SCRATCH / u.name / "fragments.list.tsv"
    with open(listing, "w") as fh:
        for p, s, n in zip(parents, start, length, strict=True):
            fh.write(f"{u.ids[p]}\t{s}\t{n}\n")
    prefix = SCRATCH / u.name / "fragments"
    contigs = u.ds.path("contigs")
    subprocess.run([str(TOOL), "fragments", str(contigs), str(listing), str(prefix)], check=True)
    k = np.fromfile(f"{prefix}.u16", dtype="<u2").reshape(len(parents), 648)[:, :136].copy()
    out = {"parent": parents, "start": start, "length": length, "kmer4": k}
    np.savez(path, **out)
    listing.unlink()
    (SCRATCH / u.name / "fragments.u16").unlink()
    return out


def simulate(u, bank: dict, noise, seed: int = 0) -> np.ndarray:
    """Fragment depth (bases per bp) from the parent's, thinned to the fragment's length."""
    rng = np.random.default_rng(seed)
    length = bank["length"].astype(np.float64)
    parent_depth = u.depth[bank["parent"]].astype(np.float64)
    o = rng.normal(-noise.bias / length, np.sqrt(noise.v_o))
    mean = parent_depth * (length[:, None] / 150.0) * np.exp(o)[:, None]
    r = noise.size[None, :]
    lam = rng.gamma(shape=r, scale=np.maximum(mean, 1e-12) / r)
    n = rng.poisson(lam)
    return (n * 150.0 / length[:, None]).astype(np.float32)


def augmented(u, bank: dict, depth: np.ndarray):
    """The universe with fragments appended as extra rows (bin = parent's bin, not
    eligible). Components must be built from `u`, not from this view."""
    p = bank["parent"]
    return dataclasses.replace(
        u,
        ids=list(u.ids) + [f"frag{i}" for i in range(len(p))],
        lengths=np.concatenate([u.lengths, bank["length"]]),
        sample=np.concatenate([u.sample, u.sample[p]]),
        eligible=np.concatenate([u.eligible, np.zeros(len(p), dtype=bool)]),
        kmer4=np.vstack([u.kmer4, bank["kmer4"].astype(np.float32)]),
        depth=np.vstack([u.depth, depth]),
        bin=np.concatenate([u.bin, u.bin[p]]),
        copy=np.concatenate([u.copy, u.copy[p]]),
    )


if __name__ == "__main__":
    for site in sys.argv[1:] or SITES:
        u = load(site)
        b = build(u)
        print(site, len(b["parent"]), "fragments, median length", int(np.median(b["length"])))
