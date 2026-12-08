"""E060 gate: E059's kNN diagnosis (step 2) on other depth tables.

Truth is used here only, on dev sites. Nothing in this folder feeds `src/binner`.

For one multi-split dev site, E059's `common.load_site` (v0's eligible contigs >= 1 kb as
E058's beside run saw them, their k-mer counts, truth and E054 loss classes under that
run), with the depth replaced by each given table. In v0's features (z-scored log TNF /
sqrt(136), 4 x z-scored log1p depth / sqrt(columns)), each contig's 10 nearest neighbours
within its sample:
- the share from its own genome copy, normalised by the reachable cap (E059's `norm`),
  overall, by length band and for the pooled lost classes (twin, contaminated, short-,
  mid- and long-contig: E059's target strata);
- what the wrong neighbours are: another genome of the same species (a strain), of the
  same genus, or more distant; reported as the share of all neighbours and as the strain
  share of the wrong ones.

Usage: python diagnose_depth.py SITE NAME=DEPTH.tsv[.gz] [NAME=DEPTH ...]
Output: diagnose-depth-<site>.json next to this script.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E059-learned-representation"))

from common import CLASSES, knn, load_site, reach_cap, same_share, tables, v0_blocks  # noqa: E402

from binner.io import read_depth  # noqa: E402

LOST = ("twin", "contaminated", "short-contig", "mid-contig", "long-contig")


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("depths", nargs="+", help="NAME=PATH")
    a = p.parse_args()
    site = load_site(a.site)
    cap = reach_cap(site.copy)
    known = site.copy >= 0
    lost = np.isin(site.cls, [CLASSES.index(c) for c in LOST])
    bp = site.lengths.astype(float)
    out: dict = {"site": a.site, "run": site.run_id, "contigs": len(site.ids), "tables": {}}
    for spec in a.depths:
        name, path = spec.split("=", 1)
        t0 = time.perf_counter()
        depth = read_depth(path).rows(site.ids)
        tnf_b, dep_b = v0_blocks(site.counts, depth)
        nbr = knn(np.hstack([tnf_b, dep_b]), site.samples)
        share = same_share(nbr, site.copy)
        t = tables(share, site, cap)
        c, sp = site.copy, site.species
        other = (c[nbr] != c[:, None]) & (c[nbr] >= 0)
        strain = other & (sp[nbr] == sp[:, None]) & (sp[:, None] >= 0)
        wrong = (c[nbr] != c[:, None]).mean(axis=1)
        entry = {
            "columns": int(depth.shape[1]),
            "all": t["all"],
            "lost_classes": {"norm": round(float(np.nanmean((share / np.where(cap > 0, cap, np.nan))[lost & (cap > 0)])), 4),
                             "norm_bp": round(float(np.nansum(((share / np.where(cap > 0, cap, np.nan)) * bp)[lost & (cap > 0)]) / bp[lost & (cap > 0)].sum()), 4)},  # noqa: E501  # fmt: skip
            "by_band": {b: v.get("norm") for b, v in t["by_band"].items()},
            "neighbours_strain": round(float(strain.mean(axis=1)[known].mean()), 4),
            "neighbours_wrong": round(float(wrong[known].mean()), 4),
            "strain_share_of_wrong": round(float(strain[known].sum() / max(1, (c[nbr] != c[:, None])[known].sum())), 4),  # noqa: E501
            "seconds": round(time.perf_counter() - t0),
        }  # fmt: skip
        out["tables"][name] = entry
        print(name, json.dumps(entry), flush=True)
    (HERE / f"diagnose-depth-{a.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
