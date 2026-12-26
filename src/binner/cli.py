"""Command-line interface.

- `binner run ...`: bin an assembly (`binner.pipeline`).
- `binner taxa --metabuli FILE --out FILE`: a taxa file for v0's taxonomy mode from
  Metabuli's classification (`binner.taxonomy`).
- `binner depth sample ...`: one sample's SAM (with secondary alignments) -> equivalence
  classes, its plain and per-assembly EM depth columns, statistics (`binner.depth`).
- `binner depth merge --out FILE SAMPLE_FILES...`: one depth table from the samples' columns;
  with `--halves`, one split depth table from `binner depth sample --halves` files (E072).
"""

from __future__ import annotations

import argparse
import contextlib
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
    p_run.add_argument(
        "--taxonomy",
        help="taxa file for the reference-assisted taxonomy mode (taxonomy_candidates, "
        "taxonomy_split)",
    )
    p_run.add_argument(
        "--features", help="features file (.npz: ids, x) for a v0 config with features: file"
    )
    p_run.add_argument(
        "--split-depth",
        help="split depth table (binner depth merge --halves) for a v0 config with "
        "features: encoder",
    )
    p_run.add_argument(
        "--reads",
        help="reads table (TSV: sample, reads_1[, reads_2]) for a v0 config with reassemble on",
    )

    p_taxa = sub.add_parser("taxa", help="write a taxa file from a classifier's output")
    p_taxa.add_argument(
        "--metabuli", required=True, help="Metabuli's classifications.tsv (--lineage 1)"
    )
    p_taxa.add_argument("--out", required=True, help="taxa file to write (TSV)")

    p_depth = sub.add_parser("depth", help="depth from SAM with secondary alignments")
    dsub = p_depth.add_subparsers(dest="depth_command", required=True)
    p_ds = dsub.add_parser(
        "sample", help="one sample's SAM -> classes, depth columns (plain, asm-em), statistics"
    )
    p_ds.add_argument("--sam", default="-", help="SAM file, or - for stdin (default)")
    p_ds.add_argument("--name", required=True, help="sample name (the depth columns' names)")
    p_ds.add_argument(
        "--out-prefix", required=True,
        help="writes PREFIX.classes.tsv.gz, PREFIX.depth.tsv.gz and PREFIX.json",
    )  # fmt: skip
    p_ds.add_argument(
        "--halves", action="store_true",
        help="also write PREFIX.halves.tsv.gz: each contig's two halves' depth (the encoder's)",
    )  # fmt: skip
    p_ds.add_argument(
        "--separator",
        help="multi-split reference: separator between assembly and contig name (e.g. C)",
    )
    p_ds.add_argument("--max-iterations", type=int, default=1000, help="EM cap (default 1000)")
    p_ds.add_argument(
        "--tolerance", type=float, default=1e-6, help="EM stop: moved-bases change (default 1e-6)"
    )
    p_ds.add_argument("--threads", type=int, default=1, help="EM threads (default: 1)")
    p_dm = dsub.add_parser("merge", help="merge sample depth files into one depth table")
    p_dm.add_argument("--out", required=True, help="depth table to write (TSV, .gz allowed)")
    p_dm.add_argument(
        "--halves", action="store_true",
        help="merge sample halves files (PREFIX.halves.tsv.gz) into a split depth table",
    )  # fmt: skip
    p_dm.add_argument(
        "files", nargs="+", help="sample depth files (PREFIX.depth.tsv.gz), or halves files"
    )

    args = parser.parse_args(argv)
    if args.command == "run":
        config = Config.from_yaml(args.config) if args.config else Config()
        result = run(
            args.contigs, args.depth, config, args.out,
            refs_dir=args.refs, cache_dir=args.cache, threads=args.threads,
            separator=args.separator, taxonomy_path=args.taxonomy, features_path=args.features,
            split_depth_path=args.split_depth, reads_path=args.reads,
        )  # fmt: skip
        json.dump(result.stats, sys.stdout, indent=1)
        sys.stdout.write("\n")
    elif args.command == "taxa":
        from binner.taxonomy import metabuli_taxa, write_taxa

        taxa = metabuli_taxa(args.metabuli)
        write_taxa(args.out, taxa)
        print(f"{len(taxa)} contigs with taxa written to {args.out}")
    elif args.command == "depth" and args.depth_command == "sample":
        from binner.depth import run_sample

        with contextlib.ExitStack() as stack:
            stream = (
                sys.stdin.buffer if args.sam == "-" else stack.enter_context(open(args.sam, "rb"))
            )
            stats = run_sample(
                stream, args.name, args.out_prefix, args.separator,
                max_iterations=args.max_iterations, tolerance=args.tolerance,
                threads=args.threads, halves=args.halves,
            )  # fmt: skip
        summary = {k: stats[k] for k in ("records", "templates", "classes", "split_templates")}
        print(json.dumps(summary | {"em": stats["em"]}))
    elif args.command == "depth" and args.depth_command == "merge":
        from binner.depth import merge_halves, merge_tables

        columns = (merge_halves if args.halves else merge_tables)(args.files, args.out)
        kind = "split depth" if args.halves else "depth"
        print(f"{len(columns)} {kind} columns written to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
