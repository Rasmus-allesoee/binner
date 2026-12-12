"""E065: the pooled pass of `src/binner` alone, on the bins of a logged run.

Truth-free. `binner.pipeline._pooled` reads the site's contigs and depth table and the
run's `bins.tsv`, exactly as it does at the end of a full run with `pooled: residual`, so a
setting can be tried without repeating the per-sample graphs.

With CLASSES=DIR in the environment, the pieces' depth comes from one EM per sample over all
pieces, on the samples' saved read classes (`pooled.py`'s `depth_from_classes`), instead of
the depth table.

With ALONE=1 the pass ignores the run's bins, bins every piece and writes the pooled bins only.

Usage: python pass_src.py SITE BASE_LABEL CONFIG OUT [KEY=VALUE ...]
OUT gets `bins.tsv`, `new-bins.tsv`, `pooled-selection.tsv` and `stats.json`.
"""

from __future__ import annotations

import gzip
import json
import os
import sys
from dataclasses import replace
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common65 as C  # noqa: E402
from pooled import depth_from_classes  # noqa: E402
from residual import logged  # noqa: E402

from binbench.datasets import cache_dir, load_registry, refs_dir, runs_dir  # noqa: E402
from binner import link  # noqa: E402
from binner.io import read_bins, write_bins  # noqa: E402
from binner.pipeline import Config, _pooled, _write_selection  # noqa: E402


def main(site: str, base: str, config: str, out: str, *keys: str) -> None:
    ds = load_registry()[site]
    cfg = Config.from_yaml(C.ROOT / "configs" / f"{config}.yaml")
    changes = {k: yaml.safe_load(v) for k, v in (x.split("=", 1) for x in keys)}
    cfg = replace(cfg, **({"pooled": "residual"} | changes))
    bins = {}
    if not os.environ.get("ALONE"):
        bins = read_bins(runs_dir() / logged(site, base) / "binner" / "bins.tsv")
    timings: dict[str, float] = {}
    if os.environ.get("CLASSES"):
        folder = Path(os.environ["CLASSES"])
        samples = {p.name.split(".")[0] for p in folder.glob("*.classes.tsv.gz")}
        with gzip.open(ds.path("depth_sam"), "rt") as fh:
            names = fh.readline().rstrip("\n").split("\t")[1:]
        if samples != set(names[: len(names) // 2]):
            raise SystemExit(f"classes of {samples}, but the depth table has {names}")

        def depth(contigs, pieces, rows, plain):
            return depth_from_classes(
                folder, names, contigs.names, contigs.length, pieces.piece, pieces.span
            )

        link.depth = depth
    added, _, stats, artifacts = _pooled(
        ds.path("contigs"), ds.path("depth_sam"), bins, cfg, timings, refs_dir=refs_dir(),
        cache_dir=cache_dir(), threads=int(os.environ.get("THREADS", os.cpu_count())),
        separator=ds.protocol["split_separator"])  # fmt: skip
    folder = Path(out)
    folder.mkdir(parents=True, exist_ok=True)
    write_bins(folder / "new-bins.tsv", added)
    write_bins(folder / "bins.tsv", bins | added)
    _write_selection(folder / "pooled-selection.tsv", artifacts["pooled_selection"])
    record = {"site": site, "base": base, "config": cfg.as_dict(), "stats": stats,
              "seconds": {k: round(v, 1) for k, v in timings.items()}}  # fmt: skip
    (folder / "stats.json").write_text(json.dumps(record, indent=1) + "\n")
    print({k: stats[k] for k in ("link", "pieces_kept", "bp_kept", "bins", "contigs_added")})
    print("graph:", stats["pass"]["multisplit"]["graphs"], record["seconds"])


if __name__ == "__main__":
    main(*sys.argv[1:])
