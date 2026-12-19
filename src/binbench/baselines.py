"""Run published binners (baselines) on a prepared dataset and collect their bins.

Milestone 1 step 6 compares our binner with SemiBin2, VAMB, MetaBAT2 and COMEBin
under one protocol (docs/benchmarks.md). Each tool runs in its own pixi
environment (pixi.toml) with its documented recommended settings; this module
only adapts the dataset's files to the tool's inputs and the tool's output to a
binning TSV. It never reads truth.

Inputs: a registered dataset folder (datasets/README.md) with `contigs`
(contigs.fna.gz), `depth` (contig_id + one strobealign `--aemb` column per
sample) and, where the card declares them, `bams` (a folder of sorted BAMs
against the same contigs) and `split_depth` (a folder of `S<n>.tsv.gz`,
strobealign `--aemb` depth on SemiBin2's contig halves; `binbench prepare
--split-depth`). The card's `split_separator` marks a multi-split dataset.

Outputs, in the output folder:
- `bins.tsv`: contig_id<TAB>bin_id, the tool's final binning, for `binbench eval`;
- `bins_<name>.tsv`: other binnings a tool writes (SemiBin2's pre-reclustering bins);
- `baseline.json`: tool, package version, command, inputs, the length floor the
  harness applied (`contigs_filtered`, COMEBin only; `--min-contig` overrides it),
  threads, wall time, peak memory, exit code and the size of each binning;
- `tool.log`: the tool's output; `tool/`: its own output folder.

Bins are converted as the tool wrote them. The harness splits multi-split bins by
sample and applies the bin floor when it scores them.
"""

from __future__ import annotations

import gzip
import json
import os
import resource
import shlex
import shutil
import subprocess
import sys
import time
from collections.abc import Callable
from dataclasses import dataclass, replace
from datetime import UTC, datetime
from pathlib import Path

from binbench.datasets import Dataset

Binning = dict[str, str]


@dataclass(frozen=True)
class Inputs:
    """The dataset files a tool may use."""

    contigs: Path
    depth: Path
    bams: list[Path]
    split_depth: list[Path]  # one file per sample: depth of each contig's halves
    separator: str | None  # multi-split datasets only


def dataset_inputs(ds: Dataset, *, ignore_bams: bool = False) -> Inputs:
    """The dataset's files; `ignore_bams` treats it as a dataset without BAMs."""
    for key in ("contigs", "depth"):
        if not ds.path(key).exists():
            raise SystemExit(f"{ds.id}: {ds.path(key)} is missing; fetch the dataset first")
    bams: list[Path] = []
    if "bams" in ds.files and not ignore_bams:
        bams = sorted(ds.path("bams").glob("*.bam"))
        if not bams:
            raise SystemExit(f"{ds.id}: no BAM files in {ds.path('bams')}")
    split_depth: list[Path] = []
    if "split_depth" in ds.files:
        split_depth = sorted(ds.path("split_depth").glob("*.tsv.gz"))  # one per sample
        if not split_depth:
            raise SystemExit(f"{ds.id}: no split-contig depth files in {ds.path('split_depth')}")
    return Inputs(
        contigs=ds.path("contigs").resolve(),
        depth=ds.path("depth").resolve(),
        bams=[p.resolve() for p in bams],
        split_depth=[p.resolve() for p in split_depth],
        separator=ds.protocol.get("split_separator"),
    )


# ---------------------------------------------------------------- input adapters


def _open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def vamb_abundance(depth: Path, dest: Path) -> Path:
    """VAMB's abundance TSV: our depth table with the first header field `contigname`."""
    with open(depth) as src, open(dest, "w") as out:
        header = src.readline().rstrip("\n").split("\t")
        out.write("\t".join(["contigname", *header[1:]]) + "\n")
        shutil.copyfileobj(src, out)
    return dest


def filter_fasta(src: Path, dest: Path, longer_than: int) -> tuple[int, int]:
    """Write the contigs longer than `longer_than` bp (COMEBin's documented input).

    Returns (contigs kept, contigs read).
    """
    kept = total = 0
    name: str | None = None
    seq: list[str] = []

    def flush(out) -> None:
        nonlocal kept
        if name is not None and sum(len(s) for s in seq) > longer_than:
            out.write(f">{name}\n{''.join(seq)}\n")
            kept += 1

    with _open_text(src) as handle, open(dest, "w") as out:
        for line in handle:
            if line.startswith(">"):
                flush(out)
                name, seq = line[1:].split()[0], []
                total += 1
            else:
                seq.append(line.strip())
        flush(out)
    return kept, total


# --------------------------------------------------------------- output readers


def read_fasta_bins(folder: Path, pattern: str, prefix: str = "") -> Binning:
    """One FASTA file per bin (optionally gzipped); the bin id is the file name stem.

    `prefix` is prepended to every contig id (SemiBin2 strips the sample prefix).
    """
    binning: Binning = {}
    for path in sorted(folder.glob(pattern)):
        label = path.name.removesuffix(".gz").rsplit(".", 1)[0]
        with _open_text(path) as handle:
            for line in handle:
                if line.startswith(">"):
                    contig = prefix + line[1:].split()[0]
                    if contig in binning:
                        raise ValueError(f"{path}: contig {contig!r} is in two bins")
                    binning[contig] = label
    return binning


def read_table_bins(
    path: Path, contig_col: str | int, bin_col: str | int, prefix: str = "", bin_prefix: str = ""
) -> Binning:
    """A two-column table. Columns are named (header row) or numbered (no header).

    Rows whose bin is -1 (unbinned) are skipped.
    """
    binning: Binning = {}
    with open(path) as handle:
        rows = (line.rstrip("\n").split("\t") for line in handle if line.strip())
        if isinstance(contig_col, str):
            header = next(rows)
            ci, bi = header.index(contig_col), header.index(bin_col)
        else:
            ci, bi = contig_col, int(bin_col)
        for row in rows:
            if row[bi] == "-1":
                continue
            binning[prefix + row[ci]] = bin_prefix + row[bi]
    return binning


# ------------------------------------------------------------------------ tools


@dataclass(frozen=True)
class Tool:
    """How to run one published binner and read its bins."""

    name: str
    env: str  # pixi environment
    package: str  # conda package whose version is recorded
    command: Callable[[Inputs, Path, Path, int, str], list[str]]
    collect: Callable[[Path, Inputs], dict[str, Binning]]
    min_contig: str  # the tool's own length rule, for the record
    # The harness gives the tool only contigs of at least this many bp (None: the tool
    # applies its own rule). `run_baseline(min_contig_bp=...)` overrides it.
    input_min_bp: int | None = None


def _metabat2_command(inp: Inputs, work: Path, tool_dir: Path, threads: int, device: str):
    (tool_dir / "bins").mkdir(parents=True, exist_ok=True)
    return [
        "metabat2", "-i", str(inp.contigs), "-a", str(inp.depth), "--cvExt",
        "-o", str(tool_dir / "bins" / "bin"), "-t", str(threads), "--seed", "1",
    ]  # fmt: skip


def _metabat2_collect(tool_dir: Path, inp: Inputs) -> dict[str, Binning]:
    return {"bins": read_fasta_bins(tool_dir / "bins", "bin.*.fa")}


def _vamb_command(inp: Inputs, work: Path, tool_dir: Path, threads: int, device: str):
    abundance = vamb_abundance(inp.depth, work / "abundance.tsv")
    split = ["-o", inp.separator] if inp.separator else ["-o"]
    return [
        "vamb", "bin", "default", "--outdir", str(tool_dir / "vamb"),
        "--fasta", str(inp.contigs), "--abundance_tsv", str(abundance),
        "-p", str(threads), "--seed", "1", *(["--cuda"] if device == "cuda" else []), *split,
    ]  # fmt: skip


def _vamb_collect(tool_dir: Path, inp: Inputs) -> dict[str, Binning]:
    # The unsplit clusters: the harness splits by sample, as VAMB's binsplit does.
    path = tool_dir / "vamb" / "vae_clusters_unsplit.tsv"
    return {"bins": read_table_bins(path, "contigname", "clustername")}


def _need_bams(inp: Inputs, tool: str) -> None:
    if not inp.bams:
        raise SystemExit(
            f"{tool} needs BAM files (a `bams` folder in the dataset card); this dataset has none"
        )


# multi_easy_bin is generate_sequence_features_multi, then train_self and bin_short for
# each sample (SemiBin2 docs/usage.md, which suggests running the steps yourself to go
# faster). E046 found its training bound by single-threaded Python (4 million pairs per
# epoch, item by item): 32 threads trained no faster than a few, so samples run side by
# side instead, one per SEMIBIN2_TRAIN_THREADS threads (E070: it was one per 6, which ran 2
# at once on 16 vCPUs where memory allows 5). Each training holds about 14 GB, so at most 5
# at once on 128 GB.
SEMIBIN2_SAMPLES_AT_ONCE = 5
SEMIBIN2_TRAIN_THREADS = 3
SEMIBIN2_MIN_ABUNDANCE_SAMPLES = 5  # SemiBin2 refuses strobealign-aemb input below this


def _semibin2_coverage(inp: Inputs) -> list[str]:
    """SemiBin2's coverage arguments: the BAMs if the dataset has them, else its
    documented strobealign-aemb route (docs/aemb.md): depth of the contig halves."""
    if inp.bams:
        return ["-b", *map(str, inp.bams)]
    if len(inp.split_depth) >= SEMIBIN2_MIN_ABUNDANCE_SAMPLES:
        return ["-a", *map(str, inp.split_depth)]
    raise SystemExit(
        "SemiBin2 needs BAM files or split-contig depth for at least "
        f"{SEMIBIN2_MIN_ABUNDANCE_SAMPLES} samples (binbench prepare --split-depth); "
        f"this dataset has {len(inp.split_depth)} depth files and no BAMs"
    )


def _semibin2_command(inp: Inputs, work: Path, tool_dir: Path, threads: int, device: str):
    coverage = _semibin2_coverage(inp)
    engine = f"--engine {'gpu' if device == 'cuda' else 'cpu'}"
    out = tool_dir / "semibin2"
    if not inp.separator:
        return [
            "SemiBin2", "single_easy_bin", "-i", str(inp.contigs), *coverage,
            "-o", str(out), "-t", str(threads),
            "--self-supervised", "--write-pre-reclustering-bins", *engine.split(),
        ]  # fmt: skip
    at_once = max(
        1, min(len(coverage) - 1, threads // SEMIBIN2_TRAIN_THREADS, SEMIBIN2_SAMPLES_AT_ONCE)
    )
    per_sample = max(1, threads // at_once)
    q = shlex.quote
    one_sample = (
        '{ SemiBin2 train_self --data "$1/data.csv" --data-split "$1/data_split.csv" -o "$1" '
        f"-t {SEMIBIN2_TRAIN_THREADS} {engine} && "
        'SemiBin2 bin_short -i "$1.fa" --model "$1/model.pt" --data "$1/data.csv" -o "$1" '
        f"-t {per_sample} --write-pre-reclustering-bins {engine}; }}"
        ' > "$1.log" 2>&1'
    )
    samples = f"{q(str(out))}/samples"
    script = "\n".join(
        [
            "set -uo pipefail",
            f"SemiBin2 generate_sequence_features_multi -i {q(str(inp.contigs))} "
            f"{' '.join(q(c) for c in coverage)} -s {q(inp.separator)} "
            f"-o {q(str(out))} -t {threads} || exit $?",
            f"ls -d {samples}/*/ | sed 's:/$::' | "
            f"xargs -P {at_once} -I{{}} bash -c {q(one_sample)} _ {{}}",
            "rc=$?",
            f'for log in {samples}/*.log; do echo "== $log"; cat "$log"; done',
            "exit $rc",
        ]
    )
    return ["bash", "-c", script]


def _semibin2_collect(tool_dir: Path, inp: Inputs) -> dict[str, Binning]:
    out = tool_dir / "semibin2"
    if not inp.separator:
        return {
            "bins": read_table_bins(out / "contig_bins.tsv", "contig", "bin"),
            "bins_prerecluster": read_fasta_bins(out / "output_prerecluster_bins", "*.fa*"),
        }
    # Multi-sample mode bins each sample on its own, with the sample prefix stripped.
    final: Binning = {}
    pre: Binning = {}
    for sample_dir in sorted(p for p in (out / "samples").iterdir() if p.is_dir()):
        sample = sample_dir.name
        prefix = f"{sample}{inp.separator}"
        final |= read_table_bins(
            sample_dir / "contig_bins.tsv", "contig", "bin", prefix=prefix, bin_prefix=f"{sample}_"
        )
        pre |= {
            contig: f"{sample}_{label}"
            for contig, label in read_fasta_bins(
                sample_dir / "output_prerecluster_bins", "*.fa*", prefix=prefix
            ).items()
        }
    return {"bins": final, "bins_prerecluster": pre}


COMEBIN_MIN_CONTIG = 1000  # COMEBin keeps contigs longer than this (its README)


def _comebin_command(inp: Inputs, work: Path, tool_dir: Path, threads: int, device: str):
    # inp.contigs is already filtered by run_baseline (Tool.input_min_bp).
    _need_bams(inp, "COMEBin")
    return [
        "run_comebin.sh", "-a", str(inp.contigs), "-o", str(tool_dir / "comebin"),
        "-p", str(inp.bams[0].parent), "-t", str(threads), "-d", device,
    ]  # fmt: skip


def _comebin_collect(tool_dir: Path, inp: Inputs) -> dict[str, Binning]:
    path = tool_dir / "comebin" / "comebin_res" / "comebin_res.tsv"
    return {"bins": read_table_bins(path, 0, 1)}


TOOLS: dict[str, Tool] = {
    t.name: t
    for t in (
        Tool(
            "metabat2",
            "metabat2",
            "metabat2",
            _metabat2_command,
            _metabat2_collect,
            "its default, 2,500 bp",
        ),
        Tool("vamb", "vamb", "vamb", _vamb_command, _vamb_collect, "its default, 2,000 bp"),
        Tool(
            "semibin2",
            "semibin2",
            "semibin",
            _semibin2_command,
            _semibin2_collect,
            "its own rule per sample, 1,000 or 2,500 bp",
        ),
        Tool(
            "comebin",
            "comebin",
            "comebin",
            _comebin_command,
            _comebin_collect,
            f"longer than {COMEBIN_MIN_CONTIG:,} bp (filtered here, as its README says)",
            input_min_bp=COMEBIN_MIN_CONTIG + 1,
        ),
    )  # fmt: skip
}


# ----------------------------------------------------------------------- runner


def pixi_executable() -> str:
    exe = os.environ.get("PIXI_EXE") or shutil.which("pixi")
    if not exe:
        raise SystemExit("pixi not found: set $PIXI_EXE or put pixi on PATH")
    return exe


def package_version(pixi: str, env: str, package: str) -> str | None:
    """The installed version and build of `package` in a pixi environment."""
    result = subprocess.run(
        [pixi, "list", "-e", env, "--json", "--frozen"], capture_output=True, text=True
    )
    if result.returncode != 0:
        return None
    for entry in json.loads(result.stdout):
        if entry.get("name") == package:
            return f"{entry['version']} ({entry.get('build', '')})"
    return None


def _peak_child_rss_gb() -> float:
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return round(peak / (1e9 if sys.platform == "darwin" else 1e6), 2)  # bytes vs KiB


def write_binning(binning: Binning, path: Path) -> None:
    with open(path, "w") as out:
        out.write("contig_id\tbin_id\n")
        for contig, label in binning.items():
            out.write(f"{contig}\t{label}\n")


def run_baseline(
    tool_name: str,
    ds: Dataset,
    out: Path,
    *,
    threads: int,
    device: str = "cpu",
    ignore_bams: bool = False,
    min_contig_bp: int | None = None,
    pixi: str | None = None,
    commit: str | None = None,
) -> dict:
    """Run one tool on a dataset; write the bins and baseline.json into `out`.

    `out` must not exist yet. `min_contig_bp` replaces the length floor of a tool whose
    input the harness filters (COMEBin); a tool with its own length rule refuses it.
    Returns the baseline record; raises SystemExit if the tool fails (the record and
    log are written first).
    """
    tool = TOOLS[tool_name]
    if min_contig_bp is not None and tool.input_min_bp is None:
        takes = ", ".join(sorted(t.name for t in TOOLS.values() if t.input_min_bp is not None))
        raise SystemExit(f"{tool.name} applies its own length rule; only {takes} take --min-contig")
    out = out.resolve()  # the tool runs in out/work, so every path must be absolute
    if out.exists():
        raise SystemExit(f"{out} exists; give a new output folder")
    inp = dataset_inputs(ds, ignore_bams=ignore_bams)
    pixi = pixi or pixi_executable()
    work, tool_dir = out / "work", out / "tool"
    work.mkdir(parents=True)
    tool_dir.mkdir()
    floor = min_contig_bp if min_contig_bp is not None else tool.input_min_bp
    filtered = None
    tool_inp = inp
    if floor is not None:
        fasta = work / f"contigs.min{floor}.fna"
        kept, read = filter_fasta(inp.contigs, fasta, floor - 1)
        filtered = {"min_bp": floor, "kept": kept, "read": read}
        tool_inp = replace(inp, contigs=fasta)
    command = tool.command(tool_inp, work, tool_dir, threads, device)
    record = {
        "tool": tool.name,
        "package": tool.package,
        "version": package_version(pixi, tool.env, tool.package),
        "env": tool.env,
        "dataset": ds.id,
        "inputs": {
            "contigs": str(inp.contigs),
            "depth": str(inp.depth),
            "bams": [str(p) for p in inp.bams],
            "split_depth": [str(p) for p in inp.split_depth],
            "split_separator": inp.separator,
            "ignore_bams": ignore_bams,
        },
        "min_contig": tool.min_contig
        if min_contig_bp is None
        else f"at least {min_contig_bp:,} bp (--min-contig; filtered here)",
        "contigs_filtered": filtered,
        "command": command,
        "threads": threads,
        "device": device,
        "binbench_commit": commit,
        "started": datetime.now(UTC).isoformat(timespec="seconds"),
    }
    start = time.monotonic()
    with open(out / "tool.log", "w") as log:
        result = subprocess.run(
            [pixi, "run", "--frozen", "-e", tool.env, "--", *command],
            stdout=log,
            stderr=subprocess.STDOUT,
            cwd=work,
        )
    record["wall_seconds"] = round(time.monotonic() - start, 1)
    record["peak_rss_gb"] = _peak_child_rss_gb()
    record["exit_code"] = result.returncode
    if result.returncode == 0:
        binnings = tool.collect(tool_dir, inp)
        record["binnings"] = {}
        for name, binning in binnings.items():
            write_binning(binning, out / f"{name}.tsv")
            record["binnings"][name] = {
                "contigs": len(binning),
                "bins": len(set(binning.values())),
            }
    (out / "baseline.json").write_text(json.dumps(record, indent=1) + "\n")
    shutil.rmtree(work)
    if result.returncode != 0:
        raise SystemExit(
            f"{tool.name} failed with exit code {result.returncode}; see {out}/tool.log"
        )
    return record


def upload(out: Path, bucket: str, name: str) -> str:
    """Copy the bins, baseline.json and tool.log (not the tool's folder) to the bucket."""
    dest = f"{bucket.rstrip('/')}/binner/baselines/{name}/"
    files = [str(p) for p in sorted(out.iterdir()) if p.is_file()]
    subprocess.run(["gcloud", "storage", "cp", *files, dest], check=True)
    return dest
