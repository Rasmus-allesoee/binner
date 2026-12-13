"""E065: the pooled pass of `src/binner` alone, on the bins of a logged run.

Truth-free. `binner.pipeline._pooled` reads the site's contigs and depth table and the run's
`bins.tsv` and `selection.tsv`, as it does at the end of a full run with `pooled: joint`, so a
setting can be tried without repeating the per-sample graphs. With ALONE=1 the run's bins
are ignored and the pooled bins are written as they are.

The gap-filling arms (`pooled: residual`) ran at commits 1053701 to 24b451e.

Usage: python pass_src.py SITE BASE_LABEL CONFIG OUT [KEY=VALUE ...]
OUT gets `bins.tsv`, `pooled.tsv`, `pooled-selection.tsv` and `stats.json`.
"""

from __future__ import annotations

import json
import os
import sys
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common65 as C  # noqa: E402
from residual import logged  # noqa: E402

from binbench.datasets import cache_dir, load_registry, refs_dir, runs_dir  # noqa: E402
from binner.io import read_bins, write_bins  # noqa: E402
from binner.pipeline import Config, _pooled, _write_selection  # noqa: E402

MARKERS = 107  # the default panel, semibin2-107


def exact(percent: str) -> float:
    """A marker percentage of the 107-marker panel from its two printed decimals.

    The join compares qualities for "at least", so 99.07 for 106 of 107 markers (99.0654)
    would lose an exact tie. It did in `20261212T225012Z-6bb3a7` (105 of marine's bins).
    """
    return round(float(percent) * MARKERS / 100) * 100 / MARKERS


def read_selection(path: Path) -> list:
    """The selected bins of a run with their marker quality, as the pipeline holds them."""
    rows = [line.split("\t") for line in path.read_text().splitlines()[1:]]
    return [(r[0], SimpleNamespace(quality=SimpleNamespace(completeness=exact(r[6]),
                                                           contamination=exact(r[7]))))
            for r in rows]  # fmt: skip


def main(site: str, base: str, config: str, out: str, *keys: str) -> None:
    ds = load_registry()[site]
    cfg = Config.from_yaml(C.ROOT / "configs" / f"{config}.yaml")
    changes = {k: yaml.safe_load(v) for k, v in (x.split("=", 1) for x in keys)}
    cfg = replace(cfg, **({"pooled": "joint"} | changes))
    bins, selection = {}, []
    if not os.environ.get("ALONE"):
        folder = runs_dir() / logged(site, base) / "binner"
        bins, selection = read_bins(folder / "bins.tsv"), read_selection(folder / "selection.tsv")
    timings: dict[str, float] = {}
    joined, _, stats, artifacts = _pooled(
        ds.path("contigs"), ds.path("depth_sam"), bins, selection, cfg, timings,
        refs_dir=refs_dir(), cache_dir=cache_dir(),
        threads=int(os.environ.get("THREADS", os.cpu_count())),
        separator=ds.protocol["split_separator"])  # fmt: skip
    folder = Path(out)
    folder.mkdir(parents=True, exist_ok=True)
    write_bins(folder / "bins.tsv", joined)
    _write_selection(folder / "pooled-selection.tsv", artifacts["pooled_selection"])
    with open(folder / "pooled.tsv", "w") as fh:
        fh.write("bin_id\tsample\tcontigs\tbp\treplaces\n")
        fh.writelines("\t".join(map(str, row)) + "\n" for row in artifacts["pooled"])
    record = {"site": site, "base": base, "config": cfg.as_dict(), "stats": stats,
              "seconds": {k: round(v, 1) for k, v in timings.items()}}  # fmt: skip
    (folder / "stats.json").write_text(json.dumps(record, indent=1) + "\n")
    print({k: v for k, v in stats.items() if k != "pass"})
    print("graph:", stats["pass"]["multisplit"]["graphs"], record["seconds"])


if __name__ == "__main__":
    main(*sys.argv[1:])
