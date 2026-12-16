"""E066: the pooled pass of `src/binner` on a logged run's bins, with a chosen linker.

Truth-free. As E065's `pass_src.py`: `binner.pipeline._pooled` reads the dataset's contigs
and `sam` depth table and the run's `bins.tsv` and `selection.tsv`, as it does at the end of
a full run with `pooled: joint`, so a linker can be tried without repeating the per-sample
graphs. The base run is the last logged run of that label on that dataset; its config is
used, with `pooled: joint`.

LINKER is `exact` (`binner.link`, D045) or `tolerant/EPS/HANG[/nosr]` (tolerant.py; `nosr`:
own-sample contigs over an end only vote). EPS is a rate, or `autoA`: A times the 10th
percentile of the divergence of cross-sample containments in a wide scan of 20,000 contigs
(`tolerant.calibrate`, truth-free); a calibrated 0 runs the exact linker itself. For the
tolerant linker `binner.link.link` is replaced for this process only, keeping its signature.

After E066 kept the tolerant linker, `src/binner` has it too: `exact` with
`pooled_tolerance=A` runs the product's own calibrated linker (the stand-in ignores `eps`).

Usage: python pass66.py DATASET BASE_LABEL LINKER OUT [--threads N] [KEY=VALUE ...]
OUT gets `bins.tsv`, `pooled.tsv`, `pooled-selection.tsv` and `stats.json`.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "src"))

import tolerant  # noqa: E402

from binbench.datasets import cache_dir, load_registry, refs_dir, results_dir, runs_dir  # noqa: E402
from binner import link  # noqa: E402
from binner.io import read_bins, write_bins  # noqa: E402
from binner.pipeline import Config, _pooled, _write_selection  # noqa: E402

MARKERS = 107  # the default panel, semibin2-107


def exact(percent: str) -> float:
    """A marker percentage from its two printed decimals (E065's pass_src.py)."""
    return round(float(percent) * MARKERS / 100) * 100 / MARKERS


def read_selection(path: Path) -> list:
    rows = [line.split("\t") for line in path.read_text().splitlines()[1:]]
    return [(r[0], SimpleNamespace(quality=SimpleNamespace(completeness=exact(r[6]),
                                                           contamination=exact(r[7]))))
            for r in rows]  # fmt: skip


EXACT = link.link
CALIBRATION: dict = {}


def tolerant_linker(eps: float | str, hang: int, sample_rules: bool):
    """A stand-in for `binner.link.link(contigs, min_overlap, threads=None)`."""

    def run(contigs, min_overlap: int = link.K, threads: int | None = None, **_):
        rate = eps
        if isinstance(eps, str):  # autoA
            CALIBRATION.update(tolerant.calibrate(contigs, threads=threads))
            q10 = CALIBRATION["q10"]
            rate = float(eps[4:]) * q10 if q10 == q10 else 0.0  # no containments: exact
            CALIBRATION["eps"] = rate
            print("calibration", CALIBRATION, flush=True)
        if rate == 0:
            return EXACT(contigs, min_overlap, threads=threads)
        return tolerant.link(contigs, rate, min_overlap=min_overlap, threads=threads, hang=hang,
                             sample_rules=sample_rules)  # fmt: skip

    return run


def logged(dataset: str, label: str) -> dict:
    rows = [json.loads(x) for x in (results_dir() / "runs.jsonl").read_text().splitlines()]
    rows = [r for r in rows if r.get("dataset") == dataset and r.get("label") == label]
    if not rows:
        raise SystemExit(f"no logged {label} run on {dataset}")
    return rows[-1]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset")
    ap.add_argument("base")
    ap.add_argument("linker")
    ap.add_argument("out")
    ap.add_argument("--threads", type=int, default=None)
    ap.add_argument("keys", nargs="*")
    args = ap.parse_args()
    ds = load_registry()[args.dataset]
    run = logged(args.dataset, args.base)
    cfg = Config.from_yaml(HERE.parents[1] / run["config"]["path"])
    changes = {k: yaml.safe_load(v) for k, v in (x.split("=", 1) for x in args.keys)}
    cfg = replace(cfg, **({"pooled": "joint"} | changes))
    kind, *params = args.linker.split("/")
    if kind == "tolerant":
        eps = params[0] if params[0].startswith("auto") else float(params[0])
        link.link = tolerant_linker(eps, int(params[1]), params[2:] != ["nosr"])
    elif kind != "exact":
        raise SystemExit(f"unknown linker {args.linker}")
    folder = runs_dir() / run["run_id"] / "binner"
    bins, selection = read_bins(folder / "bins.tsv"), read_selection(folder / "selection.tsv")
    timings: dict[str, float] = {}
    t0 = time.perf_counter()
    joined, _, stats, artifacts = _pooled(
        ds.path("contigs"), ds.path("depth_sam"), bins, selection, cfg, timings,
        refs_dir=refs_dir(), cache_dir=cache_dir(), threads=args.threads,
        separator=ds.protocol["split_separator"])  # fmt: skip
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    write_bins(out / "bins.tsv", joined)
    _write_selection(out / "pooled-selection.tsv", artifacts["pooled_selection"])
    with open(out / "pooled.tsv", "w") as fh:
        fh.write("bin_id\tsample\tcontigs\tbp\treplaces\n")
        fh.writelines("\t".join(map(str, row)) + "\n" for row in artifacts["pooled"])
    record = {"dataset": args.dataset, "base": args.base, "base_run": run["run_id"],
              "linker": args.linker, "calibration": CALIBRATION, "config": cfg.as_dict(),
              "stats": stats,
              "seconds": {k: round(v, 1) for k, v in timings.items()},
              "total_seconds": round(time.perf_counter() - t0, 1)}  # fmt: skip
    (out / "stats.json").write_text(json.dumps(record, indent=1) + "\n")
    print({k: v for k, v in stats.items() if k != "pass"})
    print("seconds:", record["seconds"], "total", record["total_seconds"])


if __name__ == "__main__":
    main()
