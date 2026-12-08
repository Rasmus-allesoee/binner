"""E059 follow-up (2026-12-08): a published learned embedding, VAMB's, on E059's kNN diagnostic.

Truth is used here only, on dev sites. Nothing in this folder feeds `src/binner`.

VAMB 5.0.4 (`vamb bin default`, seed 1, multi-split separator C, its default 2 kb floor)
was trained on Gastrointestinal with the working depth (`files.depth_card_asm_em`, 20
columns) as its abundance input, so both spaces see the same inputs. On the contigs both
cover (v0's eligible contigs that VAMB embedded, >= 2 kb), each contig's 10 nearest
neighbours within its sample, in:
- `v0`: v0's raw features (common.v0_blocks: z-scored log TNF / sqrt(136) and 4 x z-scored
  log1p depth / sqrt(20), standardised over v0's eligible contigs as v0 does);
- `vamb`: VAMB's latent means, Euclidean;
- `vamb-cosine`: the same, rows scaled to unit length (VAMB clusters by cosine distance);
- `v0+vamb`: v0's raw features beside the cosine latent, each block scaled to unit mean
  squared norm.
Reported as in E059's step 2 (common.tables, normalised by the reachable cap within the
covered contigs), plus the strain share of wrong neighbours.

Usage: python vamb_latent.py SITE VAMB_OUTDIR
Output: vamb-latent-<site>.json next to this script.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import time
from pathlib import Path

import numpy as np
from common import HERE, K, knn, load_site, reach_cap, same_share, tables, v0_blocks


def latent(outdir: Path) -> tuple[list[str], np.ndarray]:
    z = np.load(outdir / "latent.npz")
    lat = z[z.files[0]]
    comp = np.load(outdir / "composition.npz", allow_pickle=True)
    names = [str(x) for x in comp["identifiers"]]
    if len(names) != len(lat):
        mask = comp["mask"] if "mask" in comp.files else None
        if mask is not None and mask.sum() == len(lat):
            names = [n for n, m in zip(names, mask, strict=True) if m]
    if len(names) != len(lat):
        raise SystemExit(f"{len(names)} names for {len(lat)} latent rows")
    return names, lat


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("outdir", type=Path)
    a = p.parse_args()
    site = load_site(a.site)
    names, lat = latent(a.outdir)
    row = {n: i for i, n in enumerate(names)}
    keep = np.array([c in row for c in site.ids])
    print(f"{keep.sum()} of {len(keep)} eligible contigs embedded by VAMB "
          f"({len(names)} latent rows)", flush=True)  # fmt: skip
    tnf_b, dep_b = v0_blocks(site.counts, site.depth)
    v0 = np.hstack([tnf_b, dep_b])[keep]
    z = lat[[row[c] for c in np.asarray(site.ids)[keep]]].astype(np.float64)
    zc = z / np.linalg.norm(z, axis=1, keepdims=True)

    def unit(x):
        return x / np.sqrt((x**2).sum(axis=1).mean())

    spaces = {"v0": v0, "vamb": z, "vamb-cosine": zc, "v0+vamb": np.hstack([unit(v0), unit(zc)])}
    sub = dataclasses.replace(
        site, ids=list(np.asarray(site.ids)[keep]), lengths=site.lengths[keep],
        samples=site.samples[keep], counts=site.counts[keep], depth=site.depth[keep],
        genome=site.genome[keep], copy=site.copy[keep], species=site.species[keep],
        genus=site.genus[keep], cls=site.cls[keep],
    )  # fmt: skip
    cap = reach_cap(sub.copy)
    known = sub.copy >= 0
    out: dict = {"site": a.site, "run": site.run_id, "covered": int(keep.sum()),
                 "eligible": len(keep), "latent_dims": int(z.shape[1]), "k": K,
                 "spaces": {}}  # fmt: skip
    for name, x in spaces.items():
        t0 = time.perf_counter()
        nbr = knn(x, sub.samples)
        share = same_share(nbr, sub.copy)
        t = tables(share, sub, cap)
        c, sp = sub.copy, sub.species
        wrong = c[nbr] != c[:, None]
        strain = wrong & (c[nbr] >= 0) & (sp[nbr] == sp[:, None]) & (sp[:, None] >= 0)
        entry = {"all": t["all"],
                 "by_band": {b: v.get("norm") for b, v in t["by_band"].items()},
                 "by_class": {k: v.get("norm") for k, v in t["by_class"].items()},
                 "strain_share_of_wrong": round(float(strain[known].sum()
                                                      / max(1, wrong[known].sum())), 4),
                 "seconds": round(time.perf_counter() - t0)}  # fmt: skip
        out["spaces"][name] = entry
        print(name, json.dumps({k: entry[k] for k in ("all", "strain_share_of_wrong")}),
              flush=True)  # fmt: skip
    (HERE / f"vamb-latent-{a.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
