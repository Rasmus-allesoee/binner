"""E065's residual pass: v0 again on the contigs that a logged run left unbinned.

Truth-free: it reads the site's contigs, depth table and the logged run's bins only. The
contigs of at least the config's floor that no bin of the run holds are binned by v0 on
their own (features z-scored over them, one graph per sample, the same Leiden grid, markers
and selection). The new bins, named `residual_*`, join the run's bins, which stay as they
are. A genome whose contigs never formed a bin gets a second chance without the binned
genomes (and strains) around it.

Usage: python residual.py SITE BASE_LABEL CONFIG OUT [--min-completeness X]
  CONFIG is a v0 config (configs/<CONFIG>.yaml). OUT gets `bins.tsv` (the run's bins plus
  the new ones), `new-bins.tsv` and `selection.tsv` (marker quality of the new bins).
  `--min-completeness` keeps only new bins of at least that marker completeness (percent).
Score with `binbench eval`.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))

from binbench.datasets import load_registry, runs_dir  # noqa: E402
from binner.io import read_bins, read_fasta, write_bins  # noqa: E402
from binner.pipeline import Config, run  # noqa: E402


def logged(site: str, label: str) -> str:
    """The newest logged run id of a label on a site."""
    results = Path(os.environ.get("BINNER_RESULTS", ROOT / "results"))
    rows = [json.loads(x) for x in (results / "runs.jsonl").read_text().splitlines()]
    rows = [r for r in rows if r.get("label") == label and r.get("dataset") == site]
    if not rows:
        raise SystemExit(f"no logged run {label} on {site}")
    return rows[-1]["run_id"]


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("base")
    p.add_argument("config")
    p.add_argument("out", type=Path)
    p.add_argument("--min-completeness", type=float, default=0.0)
    p.add_argument("--threads", type=int, default=os.cpu_count())
    a = p.parse_args()
    ds = load_registry()[a.site]
    config = Config.from_yaml(ROOT / "configs" / f"{a.config}.yaml")
    base = read_bins(runs_dir() / logged(a.site, a.base) / "binner" / "bins.tsv")
    a.out.mkdir(parents=True, exist_ok=True)
    fasta, wanted = a.out / "residual.fna", set()
    with open(fasta, "w") as fh:
        for name, seq in read_fasta(ds.path("contigs")):
            if name not in base and len(seq) >= config.read_floor():
                fh.write(f">{name}\n{seq}\n")
                wanted.add(name)
    table = a.out / "residual-depth.tsv"
    with gzip.open(ds.path("depth_sam"), "rt") as src, open(table, "w") as dst:
        dst.write(next(src))
        dst.writelines(line for line in src if line.split("\t", 1)[0] in wanted)
    print(f"{a.site}: {len(wanted)} contigs left by {a.base} ({len(base)} binned)", flush=True)
    result = run(fasta, table, config, a.out / "pass", refs_dir=None, cache_dir=None,
                 threads=a.threads, separator=ds.protocol["split_separator"])  # fmt: skip
    quality = {}
    for line in (a.out / "pass" / "selection.tsv").read_text().splitlines():
        f = line.split("\t")
        if f[0] != "bin_id":
            quality[f[0]] = float(f[6])
    new = {c: f"residual_{b}" for c, b in result.binning.items()
           if quality[b] >= a.min_completeness}  # fmt: skip
    if set(new) & set(base):
        raise SystemExit("a contig is in two bins")
    write_bins(a.out / "new-bins.tsv", new)
    write_bins(a.out / "bins.tsv", base | new)
    for f in (fasta, table):
        f.unlink()
    print(f"{len(set(new.values()))} new bins, {len(new)} contigs; "
          f"seconds {result.stats['seconds']}")  # fmt: skip


if __name__ == "__main__":
    main()
