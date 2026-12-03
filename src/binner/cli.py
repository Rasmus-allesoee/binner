"""Command-line interface: `binner run ...`."""

from __future__ import annotations

import argparse
import json
import sys

from binner import __version__
from binner.pipeline import Config, run


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="binner", description="Bin metagenomic contigs into genomes."
    )
    parser.add_argument("--version", action="version", version=f"binner {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="bin an assembly")
    p_run.add_argument("--contigs", required=True, help="assembly FASTA (.gz allowed)")
    p_run.add_argument("--depth", help="depth TSV: contig_id then one column per sample")
    p_run.add_argument("--config", help="YAML config (default: built-in baseline)")
    p_run.add_argument("--out", required=True, help="output directory (bins.tsv, run.json)")
    p_run.add_argument("--refs", help="folder of declared reference files (default: $BINNER_REFS)")
    p_run.add_argument("--cache", help="folder for reusable stage outputs (marker tables)")
    p_run.add_argument("--threads", type=int, default=1, help="threads (default: 1)")
    p_run.add_argument(
        "--separator",
        help="multi-split input: separator between sample and contig name in the ids (e.g. C)",
    )

    args = parser.parse_args(argv)
    if args.command == "run":
        config = Config.from_yaml(args.config) if args.config else Config()
        result = run(
            args.contigs, args.depth, config, args.out,
            refs_dir=args.refs, cache_dir=args.cache, threads=args.threads,
            separator=args.separator,
        )  # fmt: skip
        json.dump(result.stats, sys.stdout, indent=1)
        sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
