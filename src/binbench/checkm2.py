"""Score a binning without truth, by CheckM2 (E070): real cohorts.

Inputs:
- the dataset's contigs (FASTA, plain or gzip) and a binning {contig: bin};
- the CheckM2 database, a DIAMOND file (`$CHECKM2DB` or the `database` argument);
- a cache folder: one TSV of CheckM2 rows per contigs file, CheckM2 version and database.

Multi-split bins are split by sample first, as `binbench.metrics` does. Bins under
`min_bin_bp` are not scored and count as neither NC nor MQ. Each scored bin is keyed by
its sorted contig ids, and CheckM2 runs only on keys missing from the cache: CheckM2
predicts each genome on its own, so a bin that two binnings share is scored once.

Output of `score`: a report with one row per scored bin (sample, bp, contigs,
completeness, contamination, the CheckM2 model used) and the summary the run log keeps:
- `nc`: bins with completeness > 90% and contamination < 5%; `mq`: > 50% and < 10%. Each
  bin counts, so a genome recovered in two samples counts twice (as Han et al. 2025 count
  MAGs); there is no truth to merge copies by;
- `quality_sum`: over MQ bins, completeness - 5 x contamination (as fractions), summed. Only
  MQ bins count, so splitting a genome into fragments cannot raise it;
- `grid`: scored bins by completeness (> 90, 70-90, 50-70) and contamination (< 5, 5-10,
  >= 10), with the same strict and closed bounds as NC and MQ;
- `nc_per_sample`, bins, `bins_scored`, `bp_scored` and `assigned_fraction` (bp in scored
  bins over all contig bp). `bp_weighted_purity` is None: purity needs truth.
"""

from __future__ import annotations

import contextlib
import csv
import hashlib
import json
import os
import shutil
import subprocess
from collections import defaultdict
from collections.abc import Callable, Mapping
from pathlib import Path

from binbench.metrics import split_by_sample
from binbench.truth import sample_of

ENV = "checkm2"  # the pixi environment holding CheckM2 (and skani)
NC = (90.0, 5.0)  # completeness >, contamination <
MQ = (50.0, 10.0)
COMPLETENESS_CLASSES = ((90.0, ">90"), (70.0, "70-90"), (50.0, "50-70"))
CONTAMINATION_CLASSES = ((5.0, "<5"), (10.0, "5-10"))  # else ">=10"
CACHE_FIELDS = ("key", "completeness", "contamination", "model", "genome_size")

# runner(bin folder, output folder, threads, database) -> path of quality_report.tsv
Runner = Callable[[Path, Path, int, Path], Path]


def bin_key(contigs: list[str]) -> str:
    """A bin's identity in the cache: the sha256 of its sorted contig ids."""
    return hashlib.sha256("\n".join(sorted(contigs)).encode()).hexdigest()[:24]


def database_path(database: str | Path | None = None) -> Path:
    path = database or os.environ.get("CHECKM2DB")
    if not path:
        raise SystemExit("CheckM2 needs its database: set $CHECKM2DB to the .dmnd file")
    path = Path(path)
    if not path.is_file():
        raise SystemExit(f"CheckM2 database {path} is missing")
    return path


def database_identity(path: Path) -> dict:
    """Name, size and sha256 of the database; the digest is kept beside it once computed."""
    side = path.with_name(path.name + ".sha256")
    if side.exists() and side.stat().st_mtime >= path.stat().st_mtime:
        digest = side.read_text().split()[0]
    else:
        from binner.pipeline import sha256_file  # the harness may use product I/O

        digest = sha256_file(path)
        with contextlib.suppress(OSError):  # a read-only folder: compute it again next time
            side.write_text(digest + "\n")
    return {"name": path.name, "bytes": path.stat().st_size, "sha256": digest}


def checkm2_version(pixi: str | None = None) -> str:
    from binbench.baselines import package_version, pixi_executable

    return package_version(pixi or pixi_executable(), ENV, "checkm2") or "unknown"


def run_checkm2(bin_dir: Path, out_dir: Path, threads: int, database: Path) -> Path:
    """CheckM2 predict on every .fna file in `bin_dir`; returns its quality report."""
    from binbench.baselines import pixi_executable

    command = [
        pixi_executable(), "run", "--frozen", "-e", ENV, "--",
        "checkm2", "predict", "--input", str(bin_dir), "-x", ".fna",
        "--output-directory", str(out_dir), "--threads", str(threads),
        "--database_path", str(database), "--remove_intermediates", "--force",
    ]  # fmt: skip
    log = out_dir.parent / "checkm2.log"
    with open(log, "w") as fh:
        result = subprocess.run(command, stdout=fh, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        raise SystemExit(f"CheckM2 failed with exit code {result.returncode}; see {log}")
    return out_dir / "quality_report.tsv"


def _read_cache(path: Path) -> dict[str, dict]:
    if not path.exists():
        return {}
    with open(path) as fh:
        return {row["key"]: row for row in csv.DictReader(fh, delimiter="\t")}


def _append_cache(path: Path, rows: list[dict]) -> None:
    new = not path.exists()
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a") as fh:
        writer = csv.DictWriter(fh, fieldnames=CACHE_FIELDS, delimiter="\t")
        if new:
            writer.writeheader()
        for row in rows:
            writer.writerow({k: row[k] for k in CACHE_FIELDS})


def _classes(completeness: float, contamination: float) -> tuple[str | None, str]:
    comp = next((name for floor, name in COMPLETENESS_CLASSES if completeness > floor), None)
    cont = next((name for top, name in CONTAMINATION_CLASSES if contamination < top), ">=10")
    return comp, cont


def score(
    contigs_path: str | Path,
    binning: Mapping[str, str],
    *,
    min_bin_bp: int,
    split_separator: str | None,
    cache_dir: str | Path,
    threads: int,
    database: str | Path | None = None,
    runner: Runner | None = None,
    version: str | None = None,
    extra_contigs: str | Path | None = None,
) -> dict:
    """CheckM2 report of a binning (see the module docstring).

    `extra_contigs` is a FASTA of contigs the run made itself (E077's reassembled bins); its
    SHA-256 joins the cache key, since such ids repeat across runs with other sequences.
    """
    from binner.io import read_fasta  # the harness may use product I/O; never the reverse

    database = database_path(database)
    db = database_identity(database)
    version = version or checkm2_version()
    runner = runner or run_checkm2
    contigs_path = Path(contigs_path)
    if split_separator:
        binning = split_by_sample(binning, split_separator)
    members: dict[str, list[str]] = defaultdict(list)
    for contig, label in binning.items():
        members[label].append(contig)

    lengths: dict[str, int] = {}
    seqs: dict[str, str] = {}
    total_bp = 0
    sources = [contigs_path] + ([Path(extra_contigs)] if extra_contigs else [])
    for source in sources:
        for name, seq in read_fasta(source):
            if source == contigs_path:
                total_bp += len(seq)
            if name in binning:
                if name in seqs:
                    raise ValueError(f"contig {name} is in both {contigs_path} and {source}")
                lengths[name] = len(seq)
                seqs[name] = seq
    missing = [c for c in binning if c not in lengths]
    if missing:
        raise ValueError(
            f"{len(missing)} binned contigs are not in {contigs_path}, e.g. {missing[0]}"
        )

    sizes = {label: sum(lengths[c] for c in cs) for label, cs in members.items()}
    scored = sorted(label for label, bp in sizes.items() if bp >= min_bin_bp)
    keys = {label: bin_key(members[label]) for label in scored}
    key_parts = [contigs_path.name, version, db["sha256"]]
    if extra_contigs:
        key_parts.append(hashlib.sha256(Path(extra_contigs).read_bytes()).hexdigest())
    tag = hashlib.sha256(json.dumps(key_parts).encode()).hexdigest()[:16]
    cache_file = Path(cache_dir) / "checkm2" / f"{tag}.tsv"
    cache = _read_cache(cache_file)
    todo = sorted({keys[label] for label in scored} - set(cache))
    if todo:
        work = Path(cache_dir) / "checkm2" / f"work-{os.getpid()}"
        shutil.rmtree(work, ignore_errors=True)
        (work / "bins").mkdir(parents=True)
        label_of = {keys[label]: label for label in scored}
        for key in todo:
            with open(work / "bins" / f"{key}.fna", "w") as out:
                for contig in sorted(members[label_of[key]]):
                    out.write(f">{contig}\n{seqs[contig]}\n")
        report = runner(work / "bins", work / "out", threads, database)
        new = []
        with open(report) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                name = row["Name"]
                new.append(
                    {
                        "key": name[: -len(".fna")] if name.endswith(".fna") else name,
                        "completeness": float(row["Completeness"]),
                        "contamination": float(row["Contamination"]),
                        "model": row.get("Completeness_Model_Used", ""),
                        "genome_size": int(float(row.get("Genome_Size") or 0)),
                    }
                )
        if {r["key"] for r in new} != set(todo):
            raise SystemExit(f"CheckM2 reported {len(new)} bins for {len(todo)} inputs")
        _append_cache(cache_file, new)
        cache.update({r["key"]: r for r in new})
        shutil.rmtree(work)
    del seqs

    rows = []
    for label in scored:
        hit = cache[keys[label]]
        comp, cont = float(hit["completeness"]), float(hit["contamination"])
        first = members[label][0]
        rows.append(
            {
                "bin": label,
                "sample": sample_of(first, split_separator) if split_separator else None,
                "bp": sizes[label],
                "contigs": len(members[label]),
                "key": keys[label],
                "completeness": comp,
                "contamination": cont,
                "model": hit["model"],
                "nc": comp > NC[0] and cont < NC[1],
                "mq": comp > MQ[0] and cont < MQ[1],
            }
        )
    protocol = {
        "evaluator": "checkm2",
        "checkm2": version,
        "database": db,
        "min_bin_bp": min_bin_bp,
        "split_separator": split_separator,
        "nc": "completeness > 90, contamination < 5 (per bin)",
        "mq": "completeness > 50, contamination < 10 (per bin)",
        "quality_sum": "over MQ bins, completeness - 5 x contamination (fractions), summed",
    }
    return {"rows": rows, "total_bp": total_bp, "bins": len(members), "protocol": protocol}


def summary(report: dict) -> dict:
    """The compact part of a CheckM2 report that goes into the run log."""
    rows = report["rows"]
    grid = {c: {k: 0 for k in ("<5", "5-10", ">=10")} for _, c in COMPLETENESS_CLASSES}
    nc_per_sample: dict[str, int] = defaultdict(int)
    for r in rows:
        comp, cont = _classes(r["completeness"], r["contamination"])
        if comp:
            grid[comp][cont] += 1
        if r["nc"] and r["sample"] is not None:
            nc_per_sample[r["sample"]] += 1
    bp_scored = sum(r["bp"] for r in rows)
    quality = sum((r["completeness"] - 5 * r["contamination"]) / 100 for r in rows if r["mq"])
    return {
        "evaluator": "checkm2",
        "nc": sum(r["nc"] for r in rows),
        "mq": sum(r["mq"] for r in rows),
        "quality_sum": round(quality, 4),
        "grid": grid,
        "nc_per_sample": dict(sorted(nc_per_sample.items())),
        "bins": report["bins"],
        "bins_scored": len(rows),
        "bp_scored": bp_scored,
        "assigned_fraction": bp_scored / report["total_bp"] if report["total_bp"] else 0.0,
        "bp_weighted_purity": None,
        "protocol": report["protocol"],
    }
