"""E059 step 2: where do raw features' nearest neighbours fail, on the working depth?

Truth is used here only, on dev sites. Nothing in this folder feeds `src/binner`.

For one multi-split dev site (E058's beside run, `common.load_site`), each contig's 10
nearest neighbours within its sample, and the share of them from its own genome copy
(E044's kNN diagnostic, as E057/E058 measured it), in these spaces:
- `v0`: v0's features (z-scored log TNF / sqrt(136), 4 x z-scored log1p depth /
  sqrt(20));
- `tnf`, `depth`: each block alone;
- `v0-eb`: v0 with TNF shrunk towards the site mean, per dimension and contig, by an
  empirical-Bayes factor tau_j^2 / (tau_j^2 + v_ij). v_ij is the sampling variance of a
  log 4-mer frequency (1 / (windows x mean frequency), in z units); tau_j^2 is the
  between-contig variance of contigs >= 10 kb minus their sampling variance. No labels;
- `v0-pca10`, `v0-pca30`: v0 with TNF projected on its leading 10 or 30 principal
  components (from contigs >= 10 kb). No labels.

Reported, overall and by length band and by the copy's class under the beside run
(`common.CLASSES`), as means over contigs of known genome (by count and by bp):
- the share per space;
- for `v0`, what the wrong neighbours are: another genome of the same species, of the
  same genus, a more distant genome, or a contig of unknown origin;
- where the missed copies' bp lie, by band and class.

Usage: pixi run python experiments/E059-learned-representation/diagnose.py SITE
Output: diagnose-<site>.json next to this script; per-contig shares in
scratch/E059/<site>/diagnose.npz.
"""

from __future__ import annotations

import argparse
import json
import time

import numpy as np

from common import (BAND_NAMES, CLASSES, HERE, KMER_SLICES, SCRATCH, knn, load_site, logfreq,
                    reach_cap, same_share, tables, v0_blocks)  # fmt: skip

MISSED = ("in pool, not selected", "twin", "contaminated", "short-contig", "mid-contig",
          "long-contig")  # fmt: skip


def eb_shrink(counts4: np.ndarray, lengths: np.ndarray, long_min: int = 10_000) -> np.ndarray:
    """Empirical-Bayes shrinkage of z-scored log TNF towards the site mean (no labels)."""
    lf = logfreq(counts4).astype(np.float64)
    mu, sd = lf.mean(axis=0), lf.std(axis=0)
    z = (lf - mu) / sd
    p = np.exp(lf).mean(axis=0)  # mean frequency per canonical 4-mer
    windows = np.maximum(counts4.sum(axis=1), 1).astype(np.float64)
    v = 1.0 / (windows[:, None] * p[None, :]) / sd[None, :] ** 2
    long = lengths >= long_min
    tau2 = np.maximum(z[long].var(axis=0) - v[long].mean(axis=0), 1e-3)
    return z * (tau2 / (tau2 + v))


def pca_tnf(tnf_block: np.ndarray, lengths: np.ndarray, dims: int, long_min: int = 10_000):
    """TNF block projected on its leading principal components, fitted on long contigs."""
    x = tnf_block[lengths >= long_min]
    x = x - x.mean(axis=0)
    _, vecs = np.linalg.eigh(x.T @ x / len(x))
    return tnf_block @ vecs[:, ::-1][:, :dims]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    args = parser.parse_args()
    site = load_site(args.site)
    lengths, band, cls = site.lengths, site.band(), site.cls
    known = site.copy >= 0
    bp = lengths.astype(np.float64)
    cap = reach_cap(site.copy)
    tnf_b, dep_b = v0_blocks(site.counts, site.depth)
    c4 = site.counts[:, KMER_SLICES[4]]
    spaces = {
        "v0": lambda: np.hstack([tnf_b, dep_b]),
        "tnf": lambda: tnf_b,
        "depth": lambda: dep_b,
        "v0-eb": lambda: np.hstack([eb_shrink(c4, lengths) / np.sqrt(136), dep_b]),
        "v0-pca10": lambda: np.hstack([pca_tnf(tnf_b, lengths, 10), dep_b]),
        "v0-pca30": lambda: np.hstack([pca_tnf(tnf_b, lengths, 30), dep_b]),
    }
    out: dict = {"site": args.site, "run": site.run_id, "contigs": len(lengths),
                 "known_contigs": int(known.sum())}  # fmt: skip
    shares = {}
    for name, make in spaces.items():
        t0 = time.perf_counter()
        nbr = knn(make(), site.samples)
        share = same_share(nbr, site.copy)
        shares[name] = share
        entry = tables(share, site, cap)
        entry["seconds"] = round(time.perf_counter() - t0)
        out[name] = entry
        print(name, entry["all"], {b: v.get("norm") for b, v in entry["by_band"].items()},
              f"{entry['seconds']} s", flush=True)  # fmt: skip
        if name == "v0":
            # What the wrong neighbours are.
            c, sp, ge = site.copy, site.species, site.genus
            other = c[nbr] != c[:, None]
            unknown_n = (c[nbr] < 0) & other
            same_sp = other & ~unknown_n & (sp[nbr] == sp[:, None]) & (sp[:, None] >= 0)
            same_ge = other & ~unknown_n & ~same_sp & (ge[nbr] == ge[:, None]) & (ge[:, None] >= 0)
            distant = other & ~unknown_n & ~same_sp & ~same_ge
            rel = {"same species": same_sp, "same genus": same_ge, "more distant": distant,
                   "unknown origin": unknown_n}  # fmt: skip
            rel_share = {r: m.mean(axis=1) for r, m in rel.items()}

            def rel_table(mask):
                return {r: round(float(v[mask].mean()), 4) if mask.any() else None
                        for r, v in rel_share.items()}  # fmt: skip

            out["wrong_neighbours"] = {
                "all": rel_table(known),
                "by_band": {b: rel_table(known & (band == i)) for i, b in enumerate(BAND_NAMES)},
                "by_class": {c: rel_table(cls == i) for i, c in enumerate(CLASSES)},
            }
            np.save(SCRATCH / args.site / "nbr-v0.npy", nbr.astype(np.int32))
    # Where the missed copies' bp lie.
    out["bp_by_class_band"] = {
        c: {b: int(bp[(cls == i) & (band == j)].sum()) for j, b in enumerate(BAND_NAMES)}
        for i, c in enumerate(CLASSES)
    }
    out["contigs_by_class_band"] = {
        c: {b: int(((cls == i) & (band == j)).sum()) for j, b in enumerate(BAND_NAMES)}
        for i, c in enumerate(CLASSES)
    }
    np.savez_compressed(SCRATCH / args.site / "diagnose.npz", band=band, cls=cls,
                        **{k.replace("-", "_"): v for k, v in shares.items()})  # fmt: skip
    (HERE / f"diagnose-{args.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
