"""`binbench`: score binnings, run the binner on registered datasets, show results.

    binbench datasets                                   list registered datasets
    binbench eval --dataset ID --bins bins.tsv          score a binning (logged)
    binbench eval --truth truth.tsv --bins bins.tsv     ad hoc scoring (not logged)
    binbench run --dataset ID --config configs/X.yaml   bin + score (logged)
    binbench run ... --depth depth.tsv                  ... with another depth table (logged)
    binbench run ... --taxonomy taxa.tsv.gz             ... with another taxa file (logged)
    binbench run ... --features x.npz                   ... an encoder's features (logged)
    binbench run ... --split-depth h.tsv.gz             ... the encoder's halves (logged)
    binbench refs [--panel NAME] [--from marker.hmm]    install a declared reference file
    binbench table [--dataset ID]                       results table from the run log
    binbench prepare --site oral [--upload]             build CAMI II datasets (cloud VM)
    binbench prepare --site oral --split-depth [--mirror-reads] [--upload]
                                                        add SemiBin2 split-contig depth (VM)
    binbench prepare --site marine --upload --mirror-reads
                                                        CAMI II marine from CAMI's archive (VM)
    binbench baseline --tool vamb --dataset ID --out D  run a published binner (no scoring)

Sealed test datasets additionally need `--milestone "<reason>"` and a clean tree.

Every scored run covers the dataset's headline universe (`min_contig_bp`) and,
when the card sets `secondary_min_contig_bp` (normally 2000), that floor too.
Both summaries go into one run record (`metrics`, `metrics_secondary`), and the
full reports to `runs/<run id>/metrics.json` and `metrics_secondary.json`.

A card without a truth file (a real cohort, E070) is scored by CheckM2 instead
(`binbench.checkm2`; its database from `$CHECKM2DB`), with no secondary universe.
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import UTC, datetime
from pathlib import Path

from binbench.datasets import Dataset, cache_dir, load_registry, refs_dir, runs_dir
from binbench.metrics import evaluate_universes, summary
from binbench.runlog import check_access, git_state, log_run, new_run_id, read_runs
from binbench.truth import load_truth


def _dataset(registry: dict[str, Dataset], dataset_id: str) -> Dataset:
    if dataset_id not in registry:
        raise SystemExit(f"unknown dataset {dataset_id!r}; see `binbench datasets`")
    ds = registry[dataset_id]
    if ds.status != "ready":
        raise SystemExit(
            f"dataset {dataset_id!r} is {ds.status!r}, not 'ready' (see datasets/README.md)"
        )
    return ds


def _score(
    ds: Dataset, bins_path: Path, args, extra_contigs: Path | None = None
) -> tuple[dict, dict | None]:
    """Headline and secondary reports; command-line options override the card.

    `extra_contigs` holds contigs the run made itself (E077's reassembled bins): CheckM2 reads
    their sequences, and truth labels them against the card's gold-standard contigs
    (`gold_contigs`, `gold_truth`; `binbench.relabel`) without changing genome sizes.
    """
    import os

    from binner.io import read_bins  # the harness may use product I/O; never the reverse

    def setting(name: str, protocol_key: str, default):
        value = getattr(args, name)
        return value if value is not None else ds.protocol.get(protocol_key, default)

    if "truth" not in ds.files:  # a real cohort: CheckM2, per bin (E070)
        from binbench import checkm2

        if args.min_contig_bp or args.secondary_min_contig_bp:
            raise SystemExit(f"{ds.id} has no truth: CheckM2 scores whole bins, no contig floor")
        report = checkm2.score(
            ds.path("contigs"),
            read_bins(bins_path),
            extra_contigs=extra_contigs,
            min_bin_bp=setting("min_bin_bp", "min_bin_bp", 0),
            split_separator=setting("split_sep", "split_separator", None),
            cache_dir=cache_dir(),
            threads=getattr(args, "threads", None) or os.cpu_count() or 1,
        )
        return report, None

    sizes = ds.path("genome_sizes") if "genome_sizes" in ds.files else None
    truth = load_truth(ds.path("truth"), genome_sizes=sizes)
    if extra_contigs is not None:
        from binbench.relabel import label_contigs

        if "gold_contigs" not in ds.files or "gold_truth" not in ds.files:
            raise SystemExit(f"{ds.id} has no gold_contigs and gold_truth to label rebuilt contigs")
        separator = setting("split_sep", "split_separator", None)
        if not separator:
            raise SystemExit("labelling rebuilt contigs needs a multi-split dataset")
        labels, lengths = label_contigs(
            extra_contigs, ds.path("gold_contigs"), ds.path("gold_truth"), separator,
            threads=getattr(args, "threads", None) or os.cpu_count() or 1,
        )  # fmt: skip
        truth = truth.with_rebuilt(labels, lengths)

    return evaluate_universes(
        read_bins(bins_path),
        truth,
        min_bin_bp=setting("min_bin_bp", "min_bin_bp", 0),
        split_separator=setting("split_sep", "split_separator", None),
        min_contig_bp=setting("min_contig_bp", "min_contig_bp", 0),
        secondary_min_contig_bp=setting("secondary_min_contig_bp", "secondary_min_contig_bp", None),
    )


def _summaries(reports: tuple[dict, dict | None]) -> dict:
    headline, secondary = reports
    if headline.get("protocol", {}).get("evaluator") == "checkm2":
        from binbench import checkm2

        return {"metrics": checkm2.summary(headline), "metrics_secondary": None}
    return {
        "metrics": summary(headline),
        "metrics_secondary": summary(secondary) if secondary else None,
    }


def _finish(
    ds: Dataset, reports: tuple[dict, dict | None], run_id: str, git: dict, args, extra: dict
) -> None:
    out = runs_dir() / run_id
    out.mkdir(parents=True, exist_ok=True)
    headline, secondary = reports
    (out / "metrics.json").write_text(json.dumps(headline, indent=1) + "\n")
    if secondary:
        (out / "metrics_secondary.json").write_text(json.dumps(secondary, indent=1) + "\n")
    record = {
        "run_id": run_id,
        "time": datetime.now(UTC).isoformat(timespec="seconds"),
        "label": args.label,
        "dataset": ds.id,
        "dataset_role": ds.role,
        "milestone": args.milestone,
        "git": git,
        **_summaries(reports),
        **extra,
    }
    log_run(record)
    print(json.dumps({"run_id": run_id, **_summaries(reports)}, indent=1))


def cmd_datasets(args) -> int:
    for ds in load_registry().values():
        print(f"{ds.id:28s} {ds.role:9s} {ds.status:9s} {ds.title}")
    return 0


def cmd_eval(args) -> int:
    if args.truth:
        truth = load_truth(args.truth, genome_sizes=args.genome_sizes)
        from binner.io import read_bins

        reports = evaluate_universes(
            read_bins(args.bins),
            truth,
            min_bin_bp=args.min_bin_bp or 0,
            split_separator=args.split_sep,
            min_contig_bp=args.min_contig_bp or 0,
            secondary_min_contig_bp=args.secondary_min_contig_bp,
        )
        print(json.dumps(_summaries(reports), indent=1))
        return 0
    ds = _dataset(load_registry(), args.dataset)
    git = git_state()
    check_access(ds, args.milestone, git)
    extra_contigs = Path(args.extra_contigs) if args.extra_contigs else None
    reports = _score(ds, Path(args.bins), args, extra_contigs)
    extra = {"bins": str(args.bins), "config": None,
             "extra_contigs": str(extra_contigs) if extra_contigs else None}  # fmt: skip
    if args.tool_meta:
        extra["tool"] = json.loads(Path(args.tool_meta).read_text())
    _finish(ds, reports, new_run_id(), git, args, extra)
    return 0


def cmd_run(args) -> int:
    import os

    from binner.pipeline import Config, run, sha256_file

    ds = _dataset(load_registry(), args.dataset)
    git = git_state()
    check_access(ds, args.milestone, git)
    config = Config.from_yaml(args.config)
    run_id = new_run_id()
    out = runs_dir() / run_id / "binner"
    depth = ds.path("depth") if "depth" in ds.files else None
    depth_override = None
    if args.depth:  # an experiment's depth table in place of the card's (E057), logged
        from binner.pipeline import sha256_file

        depth = Path(args.depth)
        depth_override = {"path": str(depth), "sha256": sha256_file(depth)}
    separator = args.split_sep if args.split_sep is not None else ds.protocol.get("split_separator")
    taxonomy = None  # v0's reference-assisted taxonomy mode (E055) reads the card's taxa file
    taxonomy_override = None
    if config.uses_taxonomy():
        if args.taxonomy:  # another taxa file (a classifier or an oracle, E069), logged
            from binner.pipeline import sha256_file

            taxonomy = Path(args.taxonomy)
            taxonomy_override = {"path": str(taxonomy), "sha256": sha256_file(taxonomy)}
        elif "taxonomy" not in ds.files:
            raise SystemExit(f"{ds.id} has no taxonomy file, which the config's taxonomy needs")
        else:
            taxonomy = ds.path("taxonomy")
    elif args.taxonomy:
        raise SystemExit("--taxonomy needs a v0 config that uses taxonomy")
    features = None  # an encoder's vectors for features: file (E071), logged with its sha256
    if args.features:
        from binner.pipeline import sha256_file

        features = {"path": args.features, "sha256": sha256_file(args.features)}
    split_depth = None  # the split depth table of features: encoder (E072), logged
    if config.method == "v0" and config.features == "encoder":
        from binner.pipeline import sha256_file

        if args.split_depth:
            path = Path(args.split_depth)
        elif "halves" in ds.files:
            path = ds.path("halves")
        else:
            raise SystemExit(f"{ds.id} has no split depth table (files: halves); the "
                             "encoder needs one (--split-depth)")  # fmt: skip
        split_depth = {"path": str(path), "sha256": sha256_file(path)}
    elif args.split_depth:
        raise SystemExit("--split-depth needs a v0 config with features: encoder")
    result = run(
        ds.path("contigs"), depth, config, out,
        refs_dir=refs_dir(), cache_dir=cache_dir(), threads=args.threads or os.cpu_count() or 1,
        separator=separator, taxonomy_path=taxonomy,
        features_path=features["path"] if features else None,
        split_depth_path=split_depth["path"] if split_depth else None,
        reads_path=args.reads,
    )  # fmt: skip
    rebuilt = out / "reassembled.fna"
    reports = _score(ds, out / "bins.tsv", args, rebuilt if rebuilt.exists() else None)
    extra = {
        "config": {"path": args.config, "digest": config.digest()},
        "reference_assisted": taxonomy is not None,
        "depth_override": depth_override,
        "taxonomy_override": taxonomy_override,
        "features": features,
        "split_depth": split_depth,
        "reads": {"path": args.reads, "sha256": sha256_file(args.reads)} if args.reads else None,
        "binner_stats": result.stats,
    }
    _finish(ds, reports, run_id, git, args, extra)
    return 0


def cmd_refs(args) -> int:
    """Install a marker panel's HMM file into the refs folder, checking its SHA-256.

    Without --from, panel semibin2-107 is taken from the `semibin2` pixi
    environment (SemiBin2's own `marker.hmm`), where the declared reference
    comes from.
    """
    from binbench.datasets import repo_root
    from binner.markers import PANELS, install_reference
    from binner.pipeline import sha256_file

    if args.panel not in PANELS:
        raise SystemExit(f"unknown panel {args.panel!r}; available: {sorted(PANELS)}")
    panel = PANELS[args.panel]
    dest_root = Path(args.refs) if args.refs else refs_dir()
    dest = dest_root / panel.filename
    if dest.exists() and sha256_file(dest) == panel.sha256:
        print(f"{panel.name}: {dest} is in place")
        return 0
    if args.source:
        source = Path(args.source)
    elif panel.name == "semibin2-107":
        pattern = ".pixi/envs/semibin2/lib/python3*/site-packages/SemiBin/marker.hmm"
        found = sorted(repo_root().glob(pattern))
        if not found:
            raise SystemExit(
                "no SemiBin2 environment: run `pixi install -e semibin2` or use --from"
            )
        source = found[0]
    else:
        raise SystemExit(f"panel {panel.name!r} needs --from PATH")
    print(f"{panel.name}: installed {install_reference(panel, source, dest_root)}")
    return 0


def _secondary_nc(record: dict) -> str:
    """NC in the secondary universe; the floor is named when it is not 2,000 bp."""
    m = record.get("metrics_secondary")
    if not m:
        return ""
    floor = m["protocol"]["min_contig_bp"]
    return str(m["nc"]) if floor == 2000 else f"{m['nc']} (≥{floor} bp)"


def _percent(value) -> str:
    return "" if value is None else f"{value:.1%}"


def cmd_table(args) -> int:
    rows = [r for r in read_runs() if not args.dataset or r["dataset"] == args.dataset]
    rows = rows[-args.last :]
    print(
        "| run | label | dataset | commit | NC | NC ≥2kb | NC pairs | NC multi | NC frag | MQ "
        "| bins | assigned | purity |"
    )
    print(
        "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
    )
    for r in rows:
        m = r["metrics"]
        commit = (r["git"].get("commit") or "none")[:7] + ("*" if r["git"].get("dirty") else "")
        frag = m.get("nc_fragment_required")
        frag = "" if frag is None else f"{frag}/{m['genomes_fragment_required']}"
        pairs = m.get("nc_genome_sample_pairs")
        label = r.get("label") or ""
        if r.get("reference_assisted"):  # the taxonomy mode: never v0's reference-free headline
            label += " (reference-assisted)"
        if m.get("evaluator") == "checkm2":  # no truth: CheckM2 bins, not genomes
            label += " (CheckM2)"
        if r.get("depth_override"):  # not the card's depth
            label += f" (depth {Path(r['depth_override']['path']).name})"
        print(
            f"| {r['run_id']} | {label} | {r['dataset']} | {commit} | {m['nc']} | "
            f"{_secondary_nc(r)} | {'' if pairs is None else pairs} | "
            f"{m.get('nc_multi_contig', '')} | {frag} | "
            f"{m['mq']} | {m['bins_scored']} | {m['assigned_fraction']:.1%} | "
            f"{_percent(m['bp_weighted_purity'])} |"
        )
    return 0


def cmd_prepare(args) -> int:
    import os

    from binbench.datasets import data_root
    from binbench.prepare import (
        ARCHIVE_SITES,
        SITES,
        add_split_depth,
        prepare_archive_site,
        prepare_site,
    )

    bucket = args.bucket or os.environ.get("BINNER_BUCKET")
    if (args.upload or args.mirror_reads) and not bucket:
        raise SystemExit("--upload and --mirror-reads need --bucket or $BINNER_BUCKET")
    archive = [name for name in args.site if name in ARCHIVE_SITES]
    if archive and len(archive) != len(args.site):
        raise SystemExit("prepare archive sites (marine) apart from the toy human sites")
    if args.mirror_reads and not archive and not args.split_depth:
        raise SystemExit("--mirror-reads works with --split-depth only (toy human sites)")
    if args.mirror_reads and archive and args.split_depth:
        raise SystemExit("an archive site's split depth reads its mirror; mirror it first")
    if archive and args.split_depth and not bucket:
        raise SystemExit("an archive site's split depth needs --bucket or $BINNER_BUCKET")
    out = Path(args.out) if args.out else data_root()
    work = Path(args.work) if args.work else out / "prepare-work"
    common = {
        "out_root": out,
        "work_root": work,
        "threads": args.threads or os.cpu_count() or 1,
        "parallel_samples": args.parallel_samples,
        "segment_streams": args.segment_streams,
        "commit": git_state().get("commit"),
    }
    for name in args.site:
        site = ARCHIVE_SITES.get(name) or SITES[name]
        if args.split_depth:
            add_split_depth(
                site, bucket=bucket, upload=args.upload, mirror_reads=args.mirror_reads,
                **common,
            )  # fmt: skip
        elif name in ARCHIVE_SITES:
            common.pop("segment_streams", None)
            prepare_archive_site(site, bucket=bucket, upload=args.upload,
                                 mirror_reads=args.mirror_reads, **common)  # fmt: skip
        else:
            prepare_site(site, bucket=bucket if args.upload else None, **common)
    return 0


def cmd_baseline(args) -> int:
    import os

    from binbench.baselines import run_baseline, upload

    bucket = args.bucket or os.environ.get("BINNER_BUCKET")
    if args.upload and not bucket:
        raise SystemExit("--upload needs --bucket or $BINNER_BUCKET")
    ds = _dataset(load_registry(), args.dataset)
    started = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    record = run_baseline(
        args.tool,
        ds,
        Path(args.out),
        threads=args.threads or os.cpu_count() or 1,
        device=args.device,
        ignore_bams=args.ignore_bams,
        min_contig_bp=args.min_contig,
        commit=git_state().get("commit"),
    )
    if args.upload:
        flags = ("-nobams" if args.ignore_bams else "") + (
            f"-min{args.min_contig}" if args.min_contig else ""
        )
        name = f"{ds.id}-{args.tool}{flags}-{started}"
        print(f"uploaded to {upload(Path(args.out), bucket, name)}")
    print(json.dumps({k: record[k] for k in ("tool", "version", "wall_seconds", "binnings")}))
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="binbench", description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("datasets", help="list registered datasets").set_defaults(func=cmd_datasets)

    def scoring_options(p):
        p.add_argument("--label", help="short name for this run in the log")
        p.add_argument("--milestone", help="reason for scoring a sealed test dataset")
        p.add_argument("--min-bin-bp", type=int, help="override the dataset's minimum bin size")
        p.add_argument("--split-sep", help="override the dataset's multi-split separator")
        p.add_argument(
            "--min-contig-bp", type=int, help="override the dataset's minimum scored contig length"
        )
        p.add_argument(
            "--secondary-min-contig-bp",
            type=int,
            help="override the dataset's secondary scored universe (e.g. 2000)",
        )

    p_eval = sub.add_parser("eval", help="score a binning")
    target = p_eval.add_mutually_exclusive_group(required=True)
    target.add_argument("--dataset", help="registered dataset id (logged)")
    target.add_argument("--truth", help="truth TSV for ad hoc scoring (not logged)")
    p_eval.add_argument("--genome-sizes", help="reference genome sizes TSV (ad hoc mode)")
    p_eval.add_argument("--bins", required=True, help="binning TSV (contig_id, bin_id)")
    p_eval.add_argument(
        "--tool-meta", help="baseline.json from `binbench baseline`, kept in the run record"
    )
    p_eval.add_argument("--threads", type=int, help="CheckM2 threads, for cards without truth")
    p_eval.add_argument("--extra-contigs", help="contigs the binning made itself (a reassembled "
                        "run's reassembled.fna), scored with the card's contigs")  # fmt: skip
    scoring_options(p_eval)
    p_eval.set_defaults(func=cmd_eval)

    p_run = sub.add_parser("run", help="run the binner on a dataset and score it")
    p_run.add_argument("--dataset", required=True)
    p_run.add_argument("--config", required=True, help="binner YAML config")
    p_run.add_argument("--threads", type=int, help="binner threads (default: all CPUs)")
    p_run.add_argument("--depth", help="a depth table instead of the card's (logged with its "
                       "sha256; experiments only)")  # fmt: skip
    p_run.add_argument("--taxonomy", help="a taxa file instead of the card's (logged with its "
                       "sha256; for v0's taxonomy mode)")  # fmt: skip
    p_run.add_argument("--features", help="a features file (.npz: ids, x) for a v0 config with "
                       "features: file (logged with its sha256)")  # fmt: skip
    p_run.add_argument("--split-depth", help="a split depth table instead of the card's "
                       "(files: halves) for features: encoder (logged, sha256)")  # fmt: skip
    p_run.add_argument("--reads", help="reads table (sample, reads_1[, reads_2]) for a v0 "
                       "config with reassemble on (logged with its sha256)")  # fmt: skip
    scoring_options(p_run)
    p_run.set_defaults(func=cmd_run)

    p_refs = sub.add_parser("refs", help="install a declared reference file (marker HMM)")
    p_refs.add_argument(
        "--panel", default="semibin2-107", help="marker panel (default: %(default)s)"
    )
    p_refs.add_argument("--from", dest="source", help="HMM file to install (default: SemiBin2's)")
    p_refs.add_argument("--refs", help="target folder (default: $BINNER_REFS or <data>/refs)")
    p_refs.set_defaults(func=cmd_refs)

    from binbench.prepare import ARCHIVE_SITES, SITES

    p_prep = sub.add_parser("prepare", help="download and prepare CAMI II data sets (VM)")
    p_prep.add_argument(
        "--site", action="append", required=True, choices=sorted({*SITES, *ARCHIVE_SITES}),
        help="toy human body site or CAMI II challenge data set (marine); repeat for "
        "several, prepared in the order given",
    )  # fmt: skip
    p_prep.add_argument("--out", help="dataset folders go here (default: $BINNER_DATA)")
    p_prep.add_argument("--work", help="scratch space (default: <out>/prepare-work)")
    p_prep.add_argument("--threads", type=int, help="mapping threads (default: all CPUs)")
    p_prep.add_argument("--parallel-samples", type=int, default=3,
                        help="read files downloaded at once")  # fmt: skip
    p_prep.add_argument("--segment-streams", type=int, default=2,
                        help="segments of one read file downloaded at once")  # fmt: skip
    p_prep.add_argument("--upload", action="store_true",
                        help="copy each dataset to <bucket>/binner/datasets/<id>/")  # fmt: skip
    p_prep.add_argument("--bucket", help="gs:// bucket (default: $BINNER_BUCKET)")
    p_prep.add_argument("--split-depth", action="store_true",
                        help="add SemiBin2's split-contig depth to a site's datasets")  # fmt: skip
    p_prep.add_argument("--mirror-reads", action="store_true",
                        help="copy each read file to <bucket>/binner/reads/<site>/ (toy human "
                        "sites: with --split-depth; archive sites: when preparing)")  # fmt: skip
    p_prep.set_defaults(func=cmd_prepare)

    from binbench.baselines import TOOLS

    p_base = sub.add_parser("baseline", help="run a published binner on a dataset (no scoring)")
    p_base.add_argument("--tool", required=True, choices=sorted(TOOLS))
    p_base.add_argument("--dataset", required=True, help="registered dataset id")
    p_base.add_argument("--out", required=True, help="new output folder")
    p_base.add_argument("--threads", type=int, help="threads (default: all CPUs)")
    p_base.add_argument("--device", choices=("cpu", "cuda"), default="cpu",
                        help="device for tools that train a network")  # fmt: skip
    p_base.add_argument("--ignore-bams", action="store_true",
                        help="treat the dataset as having no BAMs")  # fmt: skip
    p_base.add_argument("--min-contig", type=int, metavar="BP",
                        help="give the tool only contigs of at least BP bp (COMEBin; "
                        "default: its own rule, longer than 1,000 bp)")  # fmt: skip
    p_base.add_argument("--upload", action="store_true",
                        help="copy bins, baseline.json and tool.log to "
                        "<bucket>/binner/baselines/<dataset>-<tool>-<time>/")  # fmt: skip
    p_base.add_argument("--bucket", help="gs:// bucket (default: $BINNER_BUCKET)")
    p_base.set_defaults(func=cmd_baseline)

    p_table = sub.add_parser("table", help="results table from results/runs.jsonl")
    p_table.add_argument("--dataset")
    p_table.add_argument("--last", type=int, default=30)
    p_table.set_defaults(func=cmd_table)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
