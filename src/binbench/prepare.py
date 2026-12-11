"""Prepare the CAMI II toy human datasets: download, verify, map and write them.

Runs on the cloud VM inside a `scripts/gcp.sh run` job, in the `prep` pixi
environment (strobealign, samtools, pigz):

    pixi run -e prep binbench prepare --site oral --upload

Input: CAMI's public Swift store, one container per body site and one folder per
sample holding `contigs/anonymous_gsa.fasta.gz` (the sample's gold-standard
assembly), `contigs/gsa_mapping.tsv.gz` (contig -> genome) and
`reads/anonymous_reads.fq.gz` (interleaved 2 x 150 bp pairs).

Output: one folder per dataset under `--out` (default `$BINNER_DATA`), in the
layout of datasets/README.md (`contigs.fna.gz`, `depth.tsv`, `truth.tsv`,
`prepare.json`):

- `cami2-<site>`, multi-split: the concatenation of every sample's assembly.
  CAMI's contig ids already carry their sample ("S6C123"), so they are kept and
  the split separator is "C". depth.tsv has one column per sample: strobealign
  `--aemb` of that sample's reads against the concatenation. truth.tsv keeps
  CAMI's genome ids; binbench scores each genome per sample. For sites with
  `bams`, `bam/S<n>.bam` holds each sample's coordinate-sorted alignments to the
  concatenation (for COMEBin).
- `cami2-<site>-mam-s<n>` (dev sites): MAM, the site's first sample's assembly
  with every sample of the site mapped to it.
- prepare.json: sources, MD5s, sizes, SHA-256 of every output, contig, bp and
  genome counts, tool versions, the commands and the timings.

Checks, all fatal: every downloaded file must match CAMI's MD5 (read files are
segmented objects, so per 1 GiB segment; CAMI refuses byte ranges on the whole
file); each truth mapping must list exactly the assembly's contigs, with lengths
(end - start + 1) equal to the sequence lengths, and every contig id must carry
its own sample's prefix; every depth file must list the reference's contigs in
order.

Reads are downloaded a few samples at a time (`parallel_samples`), each mapped
as soon as it is complete and then deleted.

`add_split_depth` (`binbench prepare --site oral --split-depth`) adds SemiBin2's
abundance input to a site's prepared datasets, for datasets without BAMs
(SemiBin2 docs/aemb.md): each contig is cut into halves `<id>_1` and `<id>_2`
(SemiBin2's `split_contigs`, no minimum length), and every sample's reads are
mapped to the halves with strobealign `--aemb -R 6`. It reads each dataset's
`contigs.fna.gz` from `--out` or, if absent, from the bucket, and checks it
against `prepare.json`. It writes `split_depth/S<n>.tsv.gz` (one
`half<TAB>depth` line per half, in reference order) and `split_depth.json`
(inputs, commands, tools, checksums, timings). With `mirror_reads`, every
MD5-checked read file is also copied to `<bucket>/binner/reads/<site>/S<n>.fq.gz`
with a `S<n>.json` record, so later inputs need not wait for CAMI's server.
For archive sites (below) the reads come from that mirror, checked against the
record's sha256.

**CAMI II challenge data sets** (`ARCHIVE_SITES`, E064: `binbench prepare --site
marine --upload --mirror-reads`) come from CAMI's PUBLISSO archive (`frl:6425521`),
which ships one gzipped tarball per sample and kind
(`<prefix>_sample_<n>_contigs.tar.gz` with `contigs/anonymous_gsa.fasta.gz` and
`contigs/gsa_mapping.tsv.gz`; `..._reads.tar.gz` with `reads/anonymous_reads.fq.gz`)
plus a setup tarball, and lists every tarball's MD5 in `md5sums.txt`.
`prepare_archive_site` streams each tarball once, checking its MD5 while it extracts
the members it needs, and writes the multi-split dataset (`contigs.fna.gz`,
`truth.tsv`, `prepare.json`, the setup's metadata and profiles under `setup/`, each
sample's mapping under `mappings/`) with the same truth checks as above. It maps no
reads: the depth comes from `binner depth` (D039). With `mirror_reads`, each sample's
read file is extracted, recorded (the tarball's MD5, the file's sha256) and copied to
`<bucket>/binner/reads/<site>/`; samples already mirrored are skipped, so a
preempted job can resume.
"""

from __future__ import annotations

import gzip
import hashlib
import http.client
import json
import os
import shutil
import subprocess
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zlib
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import ExitStack
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import IO

SWIFT = "https://openstack.cebitec.uni-bielefeld.de:8080/swift/v1"
SEPARATOR = "C"  # CAMI contig ids: S<sample>C<n>
READ_LENGTH = 150
CHUNK = 1 << 20
RETRIES = 5
RETRY_WAIT = 10.0  # seconds before the first retry; doubles after each failure


@dataclass(frozen=True)
class Site:
    """One CAMI II toy human body site and the datasets made from it."""

    name: str  # short name used in dataset ids
    container: str  # Swift container
    stamp: str  # date prefix of the sample folders
    samples: tuple[int, ...]  # in CAMI's (numeric) order; the first is the MAM target
    mam: bool  # also write the MAM dataset (dev sites)
    bams: bool  # also write sorted BAMs against the concatenation

    @property
    def dataset_id(self) -> str:
        return f"cami2-{self.name}"

    @property
    def mam_id(self) -> str:
        return f"cami2-{self.name}-mam-s{self.samples[0]}"

    def url(self, base: str, sample: int, path: str) -> str:
        return f"{base}/{self.container}/short_read/{self.stamp}_sample_{sample}/{path}"


SITES: dict[str, Site] = {
    s.name: s
    for s in (
        Site(
            "oral",
            "CAMI_Oral",
            "2017.12.04_18.45.54",
            (6, 7, 8, 13, 14, 15, 16, 17, 18, 19),
            mam=True,
            bams=True,
        ),
        Site(
            "gastrointestinal",
            "CAMI_Gastrointestinal_tract",
            "2017.12.04_18.45.54",
            (0, 1, 2, 3, 4, 5, 9, 10, 11, 12),
            mam=True,
            bams=False,
        ),
        Site(
            "skin",
            "CAMI_Skin",
            "2017.12.04_18.56.22",
            (1, 13, 14, 15, 16, 17, 18, 19, 20, 28),
            mam=True,
            bams=False,
        ),
        Site(
            "airways",
            "CAMI_Airways",
            "2017.12.04_18.56.22",
            (4, 7, 8, 9, 10, 11, 12, 23, 26, 27),
            mam=False,
            bams=False,
        ),
        Site(
            "urogenital",
            "CAMI_Urogenital_tract",
            "2017.12.04_18.56.22",
            (0, 2, 3, 5, 6, 21, 22, 24, 25),
            mam=False,
            bams=False,
        ),
    )
}

COMMANDS = {
    "index": "strobealign -t {threads} -i -r 150 {reference}",
    "depth": "strobealign -t {threads} --use-index -r 150 -p --aemb {reference} {reads}",
    "bam": "strobealign -t {threads} --use-index -r 150 -p -U {reference} {reads} | "
    "samtools sort -@ 8 -m 2G -o S<n>.bam - && samtools index S<n>.bam",
}
SPLIT_RESCUE = "6"  # strobealign -R in SemiBin2's aemb instructions
SPLIT_COMMANDS = {
    "split": "SemiBin2 split_contigs rule: <id>_1 = seq[:len // 2], <id>_2 = seq[len // 2:]",
    "index": COMMANDS["index"].replace("{reference}", "{split reference}"),
    "split-depth": "strobealign -t {threads} --use-index -r 150 -R 6 -p --aemb "
    "{split reference} {reads}",
}


class ChecksumError(RuntimeError):
    """A download did not match the size or MD5 that CAMI's store reports."""


def log(message: str) -> None:
    print(f"[{datetime.now(UTC):%Y-%m-%dT%H:%M:%SZ}] {message}", flush=True)


# --- Downloads ------------------------------------------------------------------


def _retry(what: str, attempt: Callable[[], object]):
    for i in range(1, RETRIES + 1):
        try:
            return attempt()
        except (urllib.error.URLError, http.client.HTTPException, OSError, ChecksumError) as err:
            if i == RETRIES:
                raise
            log(f"{what}: attempt {i} failed ({err}); retrying")
            time.sleep(RETRY_WAIT * 2 ** (i - 1))


def _open(url: str, method: str = "GET"):
    return urllib.request.urlopen(urllib.request.Request(url, method=method), timeout=120)


def head(url: str) -> dict[str, str]:
    """Response headers of a HEAD request, with lower-case names."""

    def attempt():
        with _open(url, "HEAD") as response:
            return {k.lower(): v for k, v in response.headers.items()}

    return _retry(f"HEAD {url}", attempt)


def fetch(url: str, dest: Path) -> dict:
    """Download one plain object, checking it against its ETag (the object's MD5)."""

    def attempt():
        digest, size = hashlib.md5(), 0
        part = dest.with_name(dest.name + ".part")
        with _open(url) as response, open(part, "wb") as out:
            if response.headers.get("X-Object-Manifest"):
                raise ValueError(f"{url} is a segmented object; use fetch_segmented")
            etag = (response.headers.get("ETag") or "").strip('"')
            while chunk := response.read(CHUNK):
                digest.update(chunk)
                out.write(chunk)
                size += len(chunk)
        if not etag or digest.hexdigest() != etag:
            raise ChecksumError(f"{url}: MD5 {digest.hexdigest()} does not match ETag {etag!r}")
        part.replace(dest)
        return {"url": url, "bytes": size, "md5": etag}

    return _retry(f"GET {url}", attempt)


def list_objects(base: str, container: str, prefix: str) -> list[dict]:
    """All objects of a Swift container under a prefix (name, bytes, hash), paging."""
    objects: list[dict] = []
    while True:
        query = urllib.parse.urlencode(
            {"format": "json", "prefix": prefix, "marker": objects[-1]["name"] if objects else ""}
        )
        url = f"{base}/{container}/?{query}"

        def attempt(url=url):
            with _open(url) as response:
                return json.load(response)

        page = _retry(f"list {url}", attempt)
        if not page:
            return objects
        objects += page


def segments(url: str, base: str) -> tuple[int, list[dict]]:
    """Size of a (possibly segmented) object and its parts: url, offset, bytes, md5.

    CAMI stores read files as Swift dynamic large objects: the object itself is
    empty and its `X-Object-Manifest` header names a prefix in another container
    whose objects, in name order, are the file's consecutive segments.
    """
    headers = head(url)
    total = int(headers["content-length"])
    manifest = headers.get("x-object-manifest")
    if not manifest:
        return total, [{"url": url, "offset": 0, "bytes": total, "md5": headers["etag"].strip('"')}]
    container, prefix = manifest.split("/", 1)
    parts, offset = [], 0
    for obj in sorted(list_objects(base, container, prefix), key=lambda o: o["name"]):
        name = urllib.parse.quote(obj["name"], safe="/")
        parts.append(
            {
                "url": f"{base}/{container}/{name}",
                "offset": offset,
                "bytes": obj["bytes"],
                "md5": obj["hash"],
            }
        )
        offset += obj["bytes"]
    if offset != total:
        raise ChecksumError(f"{url}: segments sum to {offset} bytes, object has {total}")
    return total, parts


def _pwrite_all(fd: int, data: bytes, position: int) -> None:
    view = memoryview(data)
    while view:
        written = os.pwrite(fd, view, position)
        view, position = view[written:], position + written


def fetch_segmented(url: str, dest: Path, base: str, streams: int) -> dict:
    """Download a segmented object, `streams` segments at a time, MD5-checking each."""
    total, parts = segments(url, base)
    part_path = dest.with_name(dest.name + ".part")
    with open(part_path, "wb") as out:
        out.truncate(total)
    fd = os.open(part_path, os.O_WRONLY)
    try:

        def one(seg: dict) -> None:
            def attempt():
                digest, position = hashlib.md5(), seg["offset"]
                with _open(seg["url"]) as response:
                    while chunk := response.read(CHUNK):
                        digest.update(chunk)
                        _pwrite_all(fd, chunk, position)
                        position += len(chunk)
                got = position - seg["offset"]
                if got != seg["bytes"] or digest.hexdigest() != seg["md5"]:
                    raise ChecksumError(
                        f"{seg['url']}: {got} bytes, MD5 {digest.hexdigest()}; "
                        f"expected {seg['bytes']} bytes, MD5 {seg['md5']}"
                    )

            _retry(f"GET {seg['url']}", attempt)

        with ThreadPoolExecutor(max(1, streams)) as pool:
            list(pool.map(one, parts))
    finally:
        os.close(fd)
    part_path.replace(dest)
    return {
        "url": url,
        "bytes": total,
        "segments": [{k: p[k] for k in ("url", "bytes", "md5")} for p in parts],
    }


# --- Assemblies and truth -------------------------------------------------------


def read_mapping(path: Path) -> dict[str, tuple[str, int]]:
    """CAMI's gsa_mapping.tsv(.gz): anonymous contig id -> (genome id, length).

    The length is end_position - start_position + 1. CAMI's own `contig_id`
    column is the reference sequence accession, not the assembly's contig id.
    """
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        try:
            ci, gi, si, ei = (
                header.index(c)
                for c in ("#anonymous_contig_id", "genome_id", "start_position", "end_position")
            )
        except ValueError as err:
            raise ValueError(f"{path}: unexpected header {header}") from err
        mapping: dict[str, tuple[str, int]] = {}
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            contig = fields[ci]
            if contig in mapping:
                raise ValueError(f"{path}: contig {contig!r} listed twice")
            mapping[contig] = (fields[gi], int(fields[ei]) - int(fields[si]) + 1)
    return mapping


def unpack_assembly(
    assembly: Path,
    sample: int,
    mapping: dict[str, tuple[str, int]],
    fastas: list[IO[bytes]],
    truth: IO[str],
) -> dict:
    """Copy one sample's assembly into the open FASTA outputs and write its truth rows.

    Checks that the contigs are exactly the mapping's, with the same lengths, and
    that every id starts with the sample's own prefix ("S6C" for sample 6).
    Returns the number of contigs and bp.
    """
    prefix = f"S{sample}{SEPARATOR}"
    contigs, bp, name, length = 0, 0, None, 0

    def close() -> None:
        if name is None:
            return
        if name not in mapping:
            raise ValueError(f"sample {sample}: contig {name!r} is not in the truth mapping")
        genome, expected = mapping[name]
        if expected != length:
            raise ValueError(f"sample {sample}: {name} is {length} bp, the mapping says {expected}")
        truth.write(f"{name}\t{genome}\t{length}\n")

    with gzip.open(assembly, "rb") as handle:
        for line in handle:
            for out in fastas:
                out.write(line)
            if line.startswith(b">"):
                close()
                name = line[1:].split()[0].decode()
                if not name.startswith(prefix):
                    raise ValueError(
                        f"sample {sample}: contig {name!r} lacks the prefix {prefix!r}"
                    )
                contigs, length = contigs + 1, 0
            else:
                n = len(line.rstrip(b"\r\n"))
                length, bp = length + n, bp + n
    close()
    if contigs != len(mapping):
        raise ValueError(
            f"sample {sample}: {contigs} contigs in the assembly, {len(mapping)} mapped"
        )
    return {"contigs": contigs, "bp": bp}


# --- Mapping and depth ----------------------------------------------------------


def _run(cmd: list[str], stdout: IO | None = None) -> None:
    subprocess.run(cmd, check=True, stdout=stdout)


def _first_line(cmd: list[str]) -> str:
    out = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return (out.stdout or out.stderr).splitlines()[0].strip()


def tool_versions() -> dict[str, str]:
    return {
        "strobealign": _first_line(["strobealign", "--version"]),
        "samtools": _first_line(["samtools", "--version"]),
        "pigz": _first_line(["pigz", "--version"]),
    }


def build_index(reference: Path, threads: int) -> None:
    _run(["strobealign", "-t", str(threads), "-i", "-r", str(READ_LENGTH), str(reference)])


def map_depth(
    reference: Path, reads: Path, dest: Path, threads: int, extra: tuple[str, ...] = ()
) -> None:
    """strobealign --aemb: one `contig<TAB>depth` line per reference contig, in order."""
    part = dest.with_name(dest.name + ".part")
    with open(part, "wb") as out:
        _run(
            [
                "strobealign",
                "-t",
                str(threads),
                "--use-index",
                "-r",
                str(READ_LENGTH),
                *extra,
                "-p",
                "--aemb",
                str(reference),
                str(reads),
            ],
            stdout=out,
        )
    part.replace(dest)


def map_bam(reference: Path, reads: Path, dest: Path, threads: int) -> None:
    """Coordinate-sorted, indexed BAM of the read pairs that map (strobealign -U)."""
    part = dest.with_name(dest.name + ".part")
    align = subprocess.Popen(
        [
            "strobealign",
            "-t",
            str(threads),
            "--use-index",
            "-r",
            str(READ_LENGTH),
            "-p",
            "-U",
            str(reference),
            str(reads),
        ],
        stdout=subprocess.PIPE,
    )
    sort = subprocess.Popen(
        [
            "samtools",
            "sort",
            "-@",
            "8",
            "-m",
            "2G",
            "-T",
            str(part) + ".tmp",
            "-O",
            "bam",
            "-o",
            str(part),
            "-",
        ],
        stdin=align.stdout,
    )
    align.stdout.close()
    if sort.wait() != 0 or align.wait() != 0:
        raise subprocess.CalledProcessError(
            align.returncode or sort.returncode, "strobealign | sort"
        )
    part.replace(dest)
    _run(["samtools", "index", "-@", "8", str(dest)])


def merge_depth(contigs: list[str], columns: list[tuple[str, Path]], dest: Path) -> dict:
    """Write depth.tsv (contig_id + one column per sample) from per-sample --aemb files.

    Every file must list exactly `contigs`, in order; the values are copied as
    strobealign wrote them.
    """
    paths = [path for _, path in columns]
    with ExitStack() as stack:
        handles = [stack.enter_context(open(path)) for path in paths]
        out = stack.enter_context(open(dest, "w"))
        out.write("contig_id\t" + "\t".join(label for label, _ in columns) + "\n")
        for i, contig in enumerate(contigs):
            values = []
            for path, handle in zip(paths, handles, strict=True):
                name, _, value = handle.readline().rstrip("\n").partition("\t")
                if name != contig:
                    raise ValueError(f"{path}: line {i + 1} is {name!r}, expected {contig!r}")
                values.append(value)
            out.write(contig + "\t" + "\t".join(values) + "\n")
        for path, handle in zip(paths, handles, strict=True):
            if handle.readline():
                raise ValueError(f"{path}: more lines than the reference has contigs")
    return {"contigs": len(contigs), "samples": [label for label, _ in columns]}


def mapped_bp(depth_file: Path, lengths: dict[str, int]) -> float:
    """Sum of depth x contig length: an estimate of the bp of reads that mapped."""
    total = 0.0
    with open(depth_file) as handle:
        for line in handle:
            name, _, value = line.rstrip("\n").partition("\t")
            total += float(value) * lengths[name]
    return total


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while chunk := handle.read(CHUNK * 8):
            digest.update(chunk)
    return digest.hexdigest()


# --- One site -------------------------------------------------------------------


@dataclass
class _Reference:
    """A reference that reads are mapped to, and the dataset it becomes."""

    dataset_id: str
    kind: str  # "multi-split" or "mam"
    samples: tuple[int, ...]  # samples whose assemblies it holds
    fasta: Path
    truth: Path
    bams: bool
    contigs: list[str] = field(default_factory=list)  # in FASTA order
    lengths: dict[str, int] = field(default_factory=dict)


class _Timings:
    def __init__(self) -> None:
        self.rows: list[dict] = []

    def add(self, step: str, sample: int | None, start: float, **detail) -> float:
        seconds = round(time.monotonic() - start, 1)
        self.rows.append({"step": step, "sample": sample, "seconds": seconds, **detail})
        log(f"{step}{'' if sample is None else f' S{sample}'}: {seconds} s {detail or ''}")
        return seconds


def _read_lengths(truth: Path) -> tuple[list[str], dict[str, int]]:
    contigs, lengths = [], {}
    with open(truth) as handle:
        next(handle)
        for line in handle:
            name, _, length = line.rstrip("\n").split("\t")
            contigs.append(name)
            lengths[name] = int(length)
    return contigs, lengths


def prepare_site(
    site: Site,
    *,
    out_root: Path,
    work_root: Path,
    threads: int,
    parallel_samples: int = 3,
    segment_streams: int = 2,
    bucket: str | None = None,
    base: str = SWIFT,
    commit: str | None = None,
) -> list[Path]:
    """Prepare all datasets of one site; returns their folders (uploaded if `bucket`)."""
    started = time.monotonic()
    timings = _Timings()
    tools = tool_versions()
    work = work_root / site.name
    shutil.rmtree(work, ignore_errors=True)
    (work / "reads").mkdir(parents=True)
    log(f"site {site.name}: samples {list(site.samples)}; tools {tools}")

    # 1. Assemblies and truth mappings, all samples at once (about 1 GB per site).
    t = time.monotonic()
    inputs: dict[int, dict] = {s: {} for s in site.samples}
    with ThreadPoolExecutor(8) as pool:
        jobs = {
            pool.submit(fetch, site.url(base, s, f"contigs/{name}"), work / f"S{s}.{name}"): (
                s,
                key,
            )
            for s in site.samples
            for key, name in (
                ("assembly", "anonymous_gsa.fasta.gz"),
                ("mapping", "gsa_mapping.tsv.gz"),
            )
        }
        for job in as_completed(jobs):
            sample, key = jobs[job]
            inputs[sample][key] = job.result()
    timings.add(
        "download-assemblies", None, t, bytes=sum(i[k]["bytes"] for i in inputs.values() for k in i)
    )

    # 2. References and truth: the concatenation, and the first sample alone (MAM).
    t = time.monotonic()
    first = site.samples[0]
    refs = [
        _Reference(site.dataset_id, "multi-split", site.samples, work / "multisplit.fna",
                   work / "multisplit.truth.tsv", bams=site.bams)
    ]  # fmt: skip
    if site.mam:
        refs.append(
            _Reference(site.mam_id, "mam", (first,), work / "mam.fna", work / "mam.truth.tsv",
                       bams=False)
        )  # fmt: skip
    # One pass over each assembly writes every reference holding it, and the
    # concatenation's truth; the MAM truth is the first sample's rows of that.
    with ExitStack() as stack:
        fastas = {r.dataset_id: stack.enter_context(open(r.fasta, "wb")) for r in refs}
        truth = stack.enter_context(open(refs[0].truth, "w"))
        truth.write("contig_id\tgenome_id\tlength\n")
        for s in site.samples:
            inputs[s]["contigs"] = unpack_assembly(
                work / f"S{s}.anonymous_gsa.fasta.gz",
                s,
                read_mapping(work / f"S{s}.gsa_mapping.tsv.gz"),
                [fastas[r.dataset_id] for r in refs if s in r.samples],
                truth,
            )
    for ref in refs[1:]:
        prefix = f"S{first}{SEPARATOR}"
        with open(refs[0].truth) as src, open(ref.truth, "w") as dst:
            for i, line in enumerate(src):
                if i == 0 or line.startswith(prefix):
                    dst.write(line)
    for ref in refs:
        ref.contigs, ref.lengths = _read_lengths(ref.truth)
    timings.add(
        "references-and-truth", None, t, contigs={r.dataset_id: len(r.contigs) for r in refs}
    )
    for ref in refs:
        t = time.monotonic()
        build_index(ref.fasta, threads)
        timings.add(f"index-{ref.kind}", None, t, bp=sum(ref.lengths.values()))

    # 3. Reads: download a few samples at a time; map each as soon as it is complete.
    depth_dir = work / "depth"
    depth_dir.mkdir()
    bam_dir = out_root / site.dataset_id / "bam"
    if site.bams:
        shutil.rmtree(bam_dir, ignore_errors=True)
        bam_dir.mkdir(parents=True)
    mapped: dict[str, dict[str, float]] = {r.dataset_id: {} for r in refs}
    t_reads = time.monotonic()

    def download_reads(s: int) -> tuple[int, dict, float]:
        t0 = time.monotonic()
        meta = fetch_segmented(
            site.url(base, s, "reads/anonymous_reads.fq.gz"),
            work / "reads" / f"S{s}.fq.gz",
            base,
            segment_streams,
        )
        return s, meta, t0

    read_bytes = 0
    with ThreadPoolExecutor(max(1, parallel_samples)) as pool:
        for job in as_completed([pool.submit(download_reads, s) for s in site.samples]):
            s, meta, t0 = job.result()
            seconds = timings.add(
                "download-reads", s, t0, bytes=meta["bytes"], segments=len(meta["segments"])
            )
            meta["seconds"] = seconds
            inputs[s]["reads"] = meta
            read_bytes += meta["bytes"]
            reads = work / "reads" / f"S{s}.fq.gz"
            for ref in refs:
                t = time.monotonic()
                dest = depth_dir / f"{ref.kind}.S{s}.tsv"
                map_depth(ref.fasta, reads, dest, threads)
                mapped[ref.dataset_id][f"S{s}"] = mapped_bp(dest, ref.lengths)
                timings.add(f"map-depth-{ref.kind}", s, t)
                if ref.bams:
                    t = time.monotonic()
                    map_bam(ref.fasta, reads, bam_dir / f"S{s}.bam", threads)
                    timings.add(f"map-bam-{ref.kind}", s, t)
            reads.unlink()
    elapsed = time.monotonic() - t_reads
    timings.rows.append(
        {
            "step": "reads-total",
            "sample": None,
            "seconds": round(elapsed, 1),
            "bytes": read_bytes,
            "mb_per_s": round(read_bytes / elapsed / 1e6, 1),
        }
    )
    log(f"reads: {read_bytes / 1e9:.1f} GB downloaded and mapped in {elapsed / 60:.1f} min")

    # 4. Dataset folders, MAM first (it is small and the dev loop's first target).
    done = []
    for ref in sorted(refs, key=lambda r: r.kind != "mam"):
        t = time.monotonic()
        folder = out_root / ref.dataset_id
        folder.mkdir(parents=True, exist_ok=True)
        merge_depth(
            ref.contigs,
            [(f"S{s}", depth_dir / f"{ref.kind}.S{s}.tsv") for s in site.samples],
            folder / "depth.tsv",
        )
        shutil.copy(ref.truth, folder / "truth.tsv")
        with open(folder / "contigs.fna.gz", "wb") as out:
            _run(["pigz", "-p", str(threads), "-c", str(ref.fasta)], stdout=out)
        files = ["contigs.fna.gz", "depth.tsv", "truth.tsv"]
        if ref.bams:
            files += sorted(str(p.relative_to(folder)) for p in (folder / "bam").iterdir())
        with open(folder / "truth.tsv") as handle:
            next(handle)
            genomes = {line.split("\t")[1] for line in handle}
        record = {
            "dataset": ref.dataset_id,
            "kind": ref.kind,
            "site": site.name,
            "reference_samples": list(ref.samples),
            "depth_samples": [f"S{s}" for s in site.samples],
            "split_separator": SEPARATOR if ref.kind == "multi-split" else None,
            "contigs": len(ref.contigs),
            "bp": sum(ref.lengths.values()),
            "genomes": len(genomes),
            # Assemblies of the reference's samples; reads of every sample of the site.
            "inputs": {
                f"S{s}": {
                    k: inputs[s][k]
                    for k in ("assembly", "mapping", "contigs", "reads")
                    if k == "reads" or s in ref.samples
                }
                for s in site.samples
            },
            "mapped_bp_estimate": mapped[ref.dataset_id],
            "outputs": {
                f: {"bytes": (folder / f).stat().st_size, "sha256": sha256(folder / f)}
                for f in files
            },
            "tools": tools,
            "commands": {k: v for k, v in COMMANDS.items() if k != "bam" or ref.bams},
            "threads": threads,
            "timings": timings.rows,
            "binner_commit": commit,
            "created": datetime.now(UTC).isoformat(timespec="seconds"),
            "wall_seconds": round(time.monotonic() - started, 1),
        }
        (folder / "prepare.json").write_text(json.dumps(record, indent=1) + "\n")
        timings.add(f"write-{ref.kind}", None, t)
        if bucket:
            t = time.monotonic()
            dest = f"{bucket.rstrip('/')}/binner/datasets/"
            _run(["gcloud", "storage", "cp", "--recursive", str(folder), dest])
            timings.add(f"upload-{ref.kind}", None, t, to=dest + ref.dataset_id)
        done.append(folder)
    shutil.rmtree(work)
    log(
        f"site {site.name} done in {(time.monotonic() - started) / 60:.1f} min: "
        f"{[str(d) for d in done]}"
    )
    return done


# --- Split-contig depth for SemiBin2 (add_split_depth) ----------------------------


def gcs_cp(src: str, dest: str, *, recursive: bool = False) -> None:
    """Copy to or from Cloud Storage with gcloud, three attempts (a local copy in tests).

    An interrupted upload creates no object, so a retry is safe (E064: gcloud was killed
    mid-upload when the VM's user systemd manager stopped).
    """
    cmd = ["gcloud", "storage", "cp", *(["--recursive"] if recursive else []), src, dest]
    for attempt in range(1, 4):
        try:
            _run(cmd)
            return
        except subprocess.CalledProcessError as err:
            if attempt == 3:
                raise
            log(f"{' '.join(cmd[3:])}: attempt {attempt} failed ({err}); retrying")
            time.sleep(RETRY_WAIT * attempt)


def split_contigs(src: Path, dest: Path) -> dict[str, int]:
    """Write SemiBin2's split contigs: each contig as halves `<id>_1` and `<id>_2`.

    This is SemiBin2 2.6.1's `split_contigs` with its default minimum length of 0:
    `<id>_1` is the first `len // 2` bases and `<id>_2` the rest. Returns each
    half's length, in output order.
    """
    halves: dict[str, int] = {}
    opener = gzip.open if src.suffix == ".gz" else open

    def flush(out, name: str, chunks: list[bytes]) -> None:
        seq = b"".join(chunks)
        cut = len(seq) // 2
        for suffix, part in (("_1", seq[:cut]), ("_2", seq[cut:])):
            if not part:
                raise ValueError(f"{src}: contig {name!r} ({len(seq)} bp) is too short to split")
            halves[name + suffix] = len(part)
            out.write(b">" + (name + suffix).encode() + b"\n" + part + b"\n")

    with opener(src, "rb") as handle, open(dest, "wb") as out:
        name, chunks = None, []
        for line in handle:
            if line.startswith(b">"):
                if name is not None:
                    flush(out, name, chunks)
                name, chunks = line[1:].split()[0].decode(), []
            else:
                chunks.append(line.rstrip(b"\r\n"))
        if name is not None:
            flush(out, name, chunks)
    return halves


def compress_checked_depth(src: Path, halves: dict[str, int], dest: Path) -> float:
    """Gzip an `--aemb` file after checking it lists exactly `halves`, in order.

    Returns the sum of depth x half length, an estimate of the bp of reads mapped.
    """
    total = 0.0
    expected = iter(halves)
    part = dest.with_name(dest.name + ".part")
    with open(src) as handle, gzip.open(part, "wt", compresslevel=6) as out:
        for i, line in enumerate(handle):
            name, _, value = line.rstrip("\n").partition("\t")
            want = next(expected, None)
            if name != want:
                raise ValueError(f"{src}: line {i + 1} is {name!r}, expected {want!r}")
            total += float(value) * halves[name]
            out.write(line)
    if next(expected, None) is not None:
        raise ValueError(f"{src}: fewer lines than the split reference has halves")
    part.replace(dest)
    return total


def dataset_contigs(dataset_id: str, out_root: Path, bucket: str | None) -> tuple[Path, dict]:
    """A prepared dataset's contigs.fna.gz and prepare.json, fetched from the bucket if
    absent; the contigs must match the SHA-256 that prepare.json records."""
    folder = out_root / dataset_id
    contigs, record_path = folder / "contigs.fna.gz", folder / "prepare.json"
    if not (contigs.exists() and record_path.exists()):
        if not bucket:
            raise SystemExit(f"{folder}: no contigs.fna.gz or prepare.json, and no bucket")
        folder.mkdir(parents=True, exist_ok=True)
        for name in ("contigs.fna.gz", "prepare.json"):
            gcs_cp(f"{bucket.rstrip('/')}/binner/datasets/{dataset_id}/{name}", str(folder / name))
    record = json.loads(record_path.read_text())
    expected = record["outputs"]["contigs.fna.gz"]["sha256"]
    if sha256(contigs) != expected:
        raise ChecksumError(f"{contigs}: SHA-256 differs from prepare.json ({expected})")
    return contigs, record


def add_split_depth(
    site: Site,
    *,
    out_root: Path,
    work_root: Path,
    threads: int,
    parallel_samples: int = 2,
    segment_streams: int = 2,
    bucket: str | None = None,
    upload: bool = False,
    mirror_reads: bool = False,
    base: str = SWIFT,
    commit: str | None = None,
) -> list[Path]:
    """Add `split_depth/` to a site's prepared datasets; returns their folders.

    `bucket` is where missing contigs come from; `upload` copies the outputs there
    and `mirror_reads` copies each checked read file to `binner/reads/<site>/`.
    """
    if (upload or mirror_reads) and not bucket:
        raise ValueError("upload and mirror_reads need a bucket")
    started = time.monotonic()
    timings = _Timings()
    tools = tool_versions()
    work = work_root / f"{site.name}-split"
    shutil.rmtree(work, ignore_errors=True)
    (work / "reads").mkdir(parents=True)
    (work / "depth").mkdir()
    samples = [f"S{s}" for s in site.samples]
    log(f"site {site.name}: split-contig depth for samples {samples}; tools {tools}")

    # 1. Each dataset's contigs, checked, split into halves and indexed.
    refs = []
    kinds = [(site.dataset_id, "multi-split")] + ([(site.mam_id, "mam")] if site.mam else [])
    for dataset_id, kind in kinds:
        t = time.monotonic()
        contigs, record = dataset_contigs(dataset_id, out_root, bucket)
        if record["depth_samples"] != samples:
            raise ValueError(f"{dataset_id}: depth samples {record['depth_samples']} != {samples}")
        fasta = work / f"{kind}.split.fna"
        halves = split_contigs(contigs, fasta)
        if len(halves) != 2 * record["contigs"]:
            raise ValueError(f"{dataset_id}: {len(halves)} halves for {record['contigs']} contigs")
        timings.add(f"split-{kind}", None, t, halves=len(halves))
        t = time.monotonic()
        build_index(fasta, threads)
        timings.add(f"index-split-{kind}", None, t, bp=sum(halves.values()))
        outputs = out_root / dataset_id / "split_depth"
        shutil.rmtree(outputs, ignore_errors=True)
        outputs.mkdir()
        refs.append(
            {"id": dataset_id, "kind": kind, "fasta": fasta, "halves": halves,
             "outputs": outputs, "contigs_sha256": record["outputs"]["contigs.fna.gz"]["sha256"],
             "mapped": {}}
        )  # fmt: skip

    # 2. Reads, a few samples at a time; each is mirrored, mapped to every split
    #    reference and deleted.
    inputs: dict[str, dict] = {}
    mirror = f"{bucket.rstrip('/')}/binner/reads/{site.name}" if mirror_reads and bucket else None

    archive = isinstance(site, ArchiveSite)
    if archive and (mirror or not bucket):
        raise ValueError(
            "an archive site's split depth reads the mirror: a bucket, no mirror_reads"
        )

    def download_reads(s: int) -> tuple[int, dict, float]:
        t0 = time.monotonic()
        if archive:
            meta = mirrored_reads(bucket, site.name, s, work / "reads" / f"S{s}.fq.gz")
        else:
            meta = fetch_segmented(
                site.url(base, s, "reads/anonymous_reads.fq.gz"),
                work / "reads" / f"S{s}.fq.gz",
                base,
                segment_streams,
            )
        return s, meta, t0

    t_reads, read_bytes = time.monotonic(), 0
    with ThreadPoolExecutor(max(1, parallel_samples)) as pool:
        for job in as_completed([pool.submit(download_reads, s) for s in site.samples]):
            s, meta, t0 = job.result()
            meta["seconds"] = timings.add(
                "download-reads", s, t0, bytes=meta["bytes"], segments=len(meta.get("segments", []))
            )
            read_bytes += meta["bytes"]
            reads = work / "reads" / f"S{s}.fq.gz"
            if mirror:
                t = time.monotonic()
                meta["sha256"] = sha256(reads)
                meta["mirror"] = f"{mirror}/S{s}.fq.gz"
                gcs_cp(str(reads), meta["mirror"])
                manifest = work / f"S{s}.json"
                manifest.write_text(
                    json.dumps({"site": site.name, "sample": f"S{s}", **meta}, indent=1) + "\n"
                )
                gcs_cp(str(manifest), f"{mirror}/S{s}.json")
                timings.add("mirror-reads", s, t)
            inputs[f"S{s}"] = meta
            for ref in refs:
                t = time.monotonic()
                raw = work / "depth" / f"{ref['kind']}.S{s}.tsv"
                map_depth(ref["fasta"], reads, raw, threads, extra=("-R", SPLIT_RESCUE))
                ref["mapped"][f"S{s}"] = compress_checked_depth(
                    raw, ref["halves"], ref["outputs"] / f"S{s}.tsv.gz"
                )
                raw.unlink()
                timings.add(f"map-split-{ref['kind']}", s, t)
            reads.unlink()
    elapsed = time.monotonic() - t_reads
    timings.rows.append(
        {"step": "reads-total", "sample": None, "seconds": round(elapsed, 1), "bytes": read_bytes,
         "mb_per_s": round(read_bytes / elapsed / 1e6, 1)}
    )  # fmt: skip

    # 3. Records, and the upload.
    done = []
    for ref in refs:
        folder = out_root / ref["id"]
        files = sorted(f"split_depth/{p.name}" for p in ref["outputs"].glob("*.tsv.gz"))
        record = {
            "dataset": ref["id"],
            "kind": ref["kind"],
            "site": site.name,
            "contigs_sha256": ref["contigs_sha256"],
            "halves": len(ref["halves"]),
            "samples": samples,
            "inputs": inputs,
            "mapped_bp_estimate": ref["mapped"],
            "outputs": {
                f: {"bytes": (folder / f).stat().st_size, "sha256": sha256(folder / f)}
                for f in files
            },
            "tools": tools,
            "commands": SPLIT_COMMANDS,
            "threads": threads,
            "timings": timings.rows,
            "binner_commit": commit,
            "created": datetime.now(UTC).isoformat(timespec="seconds"),
            "wall_seconds": round(time.monotonic() - started, 1),
        }
        (folder / "split_depth.json").write_text(json.dumps(record, indent=1) + "\n")
        if upload and bucket:
            dest = f"{bucket.rstrip('/')}/binner/datasets/{ref['id']}/"
            gcs_cp(str(ref["outputs"]), dest, recursive=True)
            gcs_cp(str(folder / "split_depth.json"), dest + "split_depth.json")
        done.append(folder)
    shutil.rmtree(work)
    log(f"site {site.name} split depth done in {(time.monotonic() - started) / 60:.1f} min")
    return done


# --- CAMI II challenge data sets from CAMI's PUBLISSO archive (E064) -------------------

FRL = "https://frl.publisso.de/data/frl:6425521"
TAR_BUFFER = 1 << 20
SETUP_MEMBERS = ("config.ini", "metadata.tsv", "genome_to_id.tsv")
ARCHIVE_COMMANDS = {
    "fetch": "each tarball streamed once over HTTPS, its MD5 checked against CAMI's "
    "md5sums.txt while the members below are extracted (Python tarfile)",
    "contigs": "the samples' contigs/anonymous_gsa.fasta.gz concatenated in sample order, "
    "then pigz",
    "truth": "contigs/gsa_mapping.tsv.gz: #anonymous_contig_id -> genome_id, length "
    "end_position - start_position + 1",
    "reads": "reads/anonymous_reads.fq.gz extracted as shipped (interleaved 2 x 150 bp)",
}


@dataclass(frozen=True)
class ArchiveSite:
    """A CAMI II challenge data set in CAMI's PUBLISSO archive: one tarball per sample and kind."""

    name: str  # short name: dataset id cami2-<name>, read mirror binner/reads/<name>/
    folder: str  # the data set's folder in the archive
    prefix: str  # tarball name prefix
    samples: tuple[int, ...]
    mam: bool = False  # no MAM dataset: the archive sites are multi-split only
    bams: bool = False

    @property
    def dataset_id(self) -> str:
        return f"cami2-{self.name}"

    def key(self, kind: str) -> str:
        """A tarball's path in md5sums.txt (kind: `setup`, `sample_<n>_contigs`, ...)."""
        return f"{self.folder}/short_read/{self.prefix}_{kind}.tar.gz"

    def url(self, base: str, kind: str) -> str:
        return f"{base}/{self.key(kind)}"


ARCHIVE_SITES: dict[str, ArchiveSite] = {
    s.name: s for s in (ArchiveSite("marine", "marine", "marmgCAMI2", tuple(range(10))),)
}


def read_md5sums(base: str) -> dict[str, str]:
    """CAMI's `md5sums.txt` at the archive root: tarball path -> MD5."""

    def attempt():
        with _open(f"{base}/md5sums.txt") as response:
            return response.read().decode()

    out: dict[str, str] = {}
    for line in _retry(f"GET {base}/md5sums.txt", attempt).splitlines():
        if line.strip():
            md5, path = line.split(None, 1)
            out[path.strip().lstrip("*").removeprefix("./")] = md5.lower()
    return out


class _HashingReader:
    """A response read through MD5 (and optionally copied to a file), for tarfile's stream mode."""

    def __init__(self, raw, keep: IO[bytes] | None = None) -> None:
        self.raw, self.keep, self.md5, self.bytes = raw, keep, hashlib.md5(), 0

    def read(self, size: int = -1) -> bytes:
        data = self.raw.read(size if size and size > 0 else CHUNK)
        self.md5.update(data)
        self.bytes += len(data)
        if self.keep is not None:
            self.keep.write(data)
        return data

    def drain(self) -> None:
        """Read what tarfile left (end-of-archive padding, the gzip trailer)."""
        while self.read(CHUNK):
            pass


def fetch_tar_members(
    url: str, md5: str, wanted: dict[str, Path], keep: Path | None = None
) -> dict:
    """Stream a .tar.gz once: check the whole download's MD5 and extract the wanted members.

    `wanted` maps a member-name suffix to its destination; each suffix must match a
    regular member, and a later member of the same name supersedes an earlier one (its
    record is kept under `superseded`). Link members with a wanted name are skipped and
    listed under `links_skipped` (CAMI's marine setup lists genome_to_id.tsv again as a
    link). `keep` also writes the archive itself. Outputs
    appear only after the MD5 matched. Returns the URL, bytes, MD5 and each member's name,
    bytes and sha256.
    """

    def attempt():
        parts = {suffix: dest.with_name(dest.name + ".part") for suffix, dest in wanted.items()}
        keep_part = keep.with_name(keep.name + ".part") if keep else None
        found: dict[str, dict] = {}
        names: list[str] = []
        links: list[dict] = []
        with _open(url) as response, ExitStack() as stack:
            keep_fh = stack.enter_context(open(keep_part, "wb")) if keep_part else None
            reader = _HashingReader(response, keep_fh)
            try:
                with tarfile.open(fileobj=reader, mode="r|gz", bufsize=TAR_BUFFER) as tar:
                    for member in tar:
                        names.append(member.name)
                        hits = [s for s in wanted if member.name.endswith(s)]
                        if not hits:
                            continue
                        if len(hits) == 1 and (member.islnk() or member.issym()):
                            links.append({"member": member.name, "to": member.linkname})
                            continue  # a link to a file: the regular member carries it
                        if len(hits) > 1 or not member.isfile():
                            raise ValueError(f"{url}: member {member.name!r} (type "
                                             f"{member.type!r}) is ambiguous")
                        # A later member of the same name supersedes an earlier one, as
                        # when tar extracts (CAMI's marine setup lists one file twice).
                        earlier = found.pop(hits[0], None)
                        digest, size = hashlib.sha256(), 0
                        source = tar.extractfile(member)
                        with open(parts[hits[0]], "wb") as out:
                            while chunk := source.read(CHUNK):
                                digest.update(chunk)
                                out.write(chunk)
                                size += len(chunk)
                        if size != member.size:
                            raise ChecksumError(
                                f"{url}: {member.name} gave {size} of {member.size} bytes"
                            )
                        found[hits[0]] = {"member": member.name, "bytes": size,
                                          "sha256": digest.hexdigest()}  # fmt: skip
                        if earlier:
                            found[hits[0]]["superseded"] = [
                                *earlier.pop("superseded", []), earlier
                            ]
                reader.drain()
            except (tarfile.TarError, EOFError, zlib.error) as err:
                raise ChecksumError(f"{url}: damaged stream ({err})") from err
        if reader.md5.hexdigest() != md5:
            raise ChecksumError(f"{url}: MD5 {reader.md5.hexdigest()} does not match {md5}")
        missing = sorted(set(wanted) - set(found))
        if missing:
            raise ValueError(f"{url}: no member ends with {missing}; members: {names}")
        for suffix, part in parts.items():
            part.replace(wanted[suffix])
        if keep_part:
            keep_part.replace(keep)
        out = {"url": url, "bytes": reader.bytes, "md5": md5, "members": found}
        return out | ({"links_skipped": links} if links else {})

    return _retry(f"GET {url}", attempt)


def gcs_exists(path: str) -> bool:
    """Whether a Cloud Storage object exists (replaced by a local check in tests)."""
    result = subprocess.run(["gcloud", "storage", "ls", path], capture_output=True)
    return result.returncode == 0


def mirrored_reads(bucket: str, site_name: str, sample: int, dest: Path) -> dict:
    """A sample's read file from the bucket's mirror, checked against its record's sha256."""
    source = f"{bucket.rstrip('/')}/binner/reads/{site_name}/S{sample}"
    record_path = dest.with_name(dest.name + ".json")
    gcs_cp(source + ".json", str(record_path))
    record = json.loads(record_path.read_text())
    gcs_cp(source + ".fq.gz", str(dest))
    got = sha256(dest)
    if got != record["sha256"]:
        raise ChecksumError(f"{source}.fq.gz: sha256 {got} differs from its record")
    record_path.unlink()
    return {"mirror": source + ".fq.gz", "bytes": dest.stat().st_size, "sha256": got}


def prepare_archive_site(
    site: ArchiveSite,
    *,
    out_root: Path,
    work_root: Path,
    threads: int,
    parallel_samples: int = 3,
    bucket: str | None = None,
    upload: bool = False,
    mirror_reads: bool = False,
    base: str = FRL,
    commit: str | None = None,
) -> Path:
    """Prepare an archive site's multi-split dataset (and mirror its reads); returns its folder.

    A dataset already in the bucket (its prepare.json) is not made again, and samples
    whose read record is already in the mirror are skipped.
    """
    if (upload or mirror_reads) and not bucket:
        raise ValueError("upload and mirror_reads need a bucket")
    started = time.monotonic()
    timings = _Timings()
    work = work_root / site.name
    shutil.rmtree(work, ignore_errors=True)
    (work / "reads").mkdir(parents=True)
    folder = out_root / site.dataset_id
    datasets = f"{bucket.rstrip('/')}/binner/datasets/{site.dataset_id}" if bucket else None
    md5s = read_md5sums(base)
    log(f"archive site {site.name}: samples {list(site.samples)}; {len(md5s)} MD5s listed")

    if upload and gcs_exists(f"{datasets}/prepare.json"):
        log(f"{site.dataset_id}: already in the bucket; not made again")
    else:
        _prepare_archive_dataset(site, folder, work, threads, parallel_samples, base, md5s,
                                 timings, commit, started)  # fmt: skip
        if upload:
            t = time.monotonic()
            gcs_cp(str(work / "setup.tar.gz"), f"{datasets}/sources/{site.prefix}_setup.tar.gz")
            for name in sorted(p.name for p in folder.iterdir()):
                if name != "prepare.json":
                    gcs_cp(str(folder / name), f"{datasets}/", recursive=(folder / name).is_dir())
            gcs_cp(str(folder / "prepare.json"), f"{datasets}/prepare.json")  # the done mark
            timings.add("upload-dataset", None, t, to=datasets)

    if mirror_reads:
        mirror = f"{bucket.rstrip('/')}/binner/reads/{site.name}"
        todo = [s for s in site.samples if not gcs_exists(f"{mirror}/S{s}.json")]
        log(f"reads: {len(todo)} of {len(site.samples)} samples to mirror")

        def one(s: int) -> dict:
            t0 = time.monotonic()
            reads = work / "reads" / f"S{s}.fq.gz"
            meta = fetch_tar_members(site.url(base, f"sample_{s}_reads"),
                                     md5s[site.key(f"sample_{s}_reads")],
                                     {"/reads/anonymous_reads.fq.gz": reads})  # fmt: skip
            member = meta["members"]["/reads/anonymous_reads.fq.gz"]
            record = {"site": site.name, "sample": f"S{s}", "url": meta["url"],
                      "archive_bytes": meta["bytes"], "archive_md5": meta["md5"],
                      "member": member["member"], "bytes": member["bytes"],
                      "sha256": member["sha256"], "mirror": f"{mirror}/S{s}.fq.gz",
                      "seconds": round(time.monotonic() - t0, 1)}  # fmt: skip
            manifest = work / "reads" / f"S{s}.json"
            manifest.write_text(json.dumps(record, indent=1) + "\n")
            gcs_cp(str(reads), record["mirror"])
            gcs_cp(str(manifest), f"{mirror}/S{s}.json")  # the done mark
            reads.unlink()
            timings.add("mirror-reads", s, t0, bytes=member["bytes"])
            return record

        t_reads = time.monotonic()
        with ThreadPoolExecutor(max(1, parallel_samples)) as pool:
            records = [job.result() for job in as_completed([pool.submit(one, s) for s in todo])]
        elapsed = time.monotonic() - t_reads
        total = sum(r["archive_bytes"] for r in records)
        log(f"reads: {total / 1e9:.1f} GB in {elapsed / 60:.1f} min "
            f"({total / max(elapsed, 1e-9) / 1e6:.1f} MB/s)")  # fmt: skip
    shutil.rmtree(work)
    log(f"archive site {site.name} done in {(time.monotonic() - started) / 60:.1f} min")
    return folder


def _prepare_archive_dataset(
    site: ArchiveSite, folder: Path, work: Path, threads: int, parallel_samples: int,
    base: str, md5s: dict[str, str], timings: _Timings, commit: str | None, started: float,
) -> None:  # fmt: skip
    """Download the setup and contigs tarballs and write the dataset folder (no depth)."""
    shutil.rmtree(folder, ignore_errors=True)
    (folder / "setup").mkdir(parents=True)
    (folder / "mappings").mkdir()

    # 1. The setup tarball (kept whole as a source) and its small files.
    t = time.monotonic()
    names = [*SETUP_MEMBERS, *(f"taxonomic_profile_{s}.txt" for s in site.samples)]
    setup = fetch_tar_members(site.url(base, "setup"), md5s[site.key("setup")],
                              {f"/{n}": folder / "setup" / n for n in names},
                              keep=work / "setup.tar.gz")  # fmt: skip
    timings.add("download-setup", None, t, bytes=setup["bytes"])

    # 2. Every sample's contigs tarball, a few at a time.
    t = time.monotonic()
    inputs: dict[int, dict] = {}

    def contigs(s: int) -> tuple[int, dict]:
        return s, fetch_tar_members(
            site.url(base, f"sample_{s}_contigs"), md5s[site.key(f"sample_{s}_contigs")],
            {"/contigs/anonymous_gsa.fasta.gz": work / f"S{s}.anonymous_gsa.fasta.gz",
             "/contigs/gsa_mapping.tsv.gz": folder / "mappings" / f"S{s}.gsa_mapping.tsv.gz"},
        )  # fmt: skip

    with ThreadPoolExecutor(max(1, parallel_samples)) as pool:
        for job in as_completed([pool.submit(contigs, s) for s in site.samples]):
            s, meta = job.result()
            inputs[s] = {"archive": meta}
    fetched = sum(i["archive"]["bytes"] for i in inputs.values())
    timings.add("download-contigs", None, t, bytes=fetched)

    # 3. The concatenation and its truth, with prepare_site's checks.
    t = time.monotonic()
    fasta = work / "multisplit.fna"
    with open(fasta, "wb") as out, open(folder / "truth.tsv", "w") as truth:
        truth.write("contig_id\tgenome_id\tlength\n")
        for s in site.samples:
            inputs[s]["contigs"] = unpack_assembly(
                work / f"S{s}.anonymous_gsa.fasta.gz", s,
                read_mapping(folder / "mappings" / f"S{s}.gsa_mapping.tsv.gz"), [out], truth,
            )  # fmt: skip
            (work / f"S{s}.anonymous_gsa.fasta.gz").unlink()
    with open(folder / "contigs.fna.gz", "wb") as out:
        _run(["pigz", "-p", str(threads), "-c", str(fasta)], stdout=out)
    fasta.unlink()
    contig_ids, lengths = _read_lengths(folder / "truth.tsv")
    with open(folder / "truth.tsv") as handle:
        next(handle)
        genomes = {line.split("\t")[1] for line in handle}
    timings.add("references-and-truth", None, t, contigs=len(contig_ids))

    files = ["contigs.fna.gz", "truth.tsv",
             *sorted(f"setup/{p.name}" for p in (folder / "setup").iterdir()),
             *sorted(f"mappings/{p.name}" for p in (folder / "mappings").iterdir())]  # fmt: skip
    record = {
        "dataset": site.dataset_id,
        "kind": "multi-split",
        "site": site.name,
        "reference_samples": list(site.samples),
        "depth_samples": [f"S{s}" for s in site.samples],
        "split_separator": SEPARATOR,
        "contigs": len(contig_ids),
        "bp": sum(lengths.values()),
        "genomes": len(genomes),
        "inputs": {f"S{s}": inputs[s] for s in site.samples},
        "setup": setup,
        "outputs": {f: {"bytes": (folder / f).stat().st_size, "sha256": sha256(folder / f)}
                    for f in files},  # fmt: skip
        "tools": {"pigz": _first_line(["pigz", "--version"])},
        "commands": ARCHIVE_COMMANDS,
        "threads": threads,
        "timings": timings.rows,
        "binner_commit": commit,
        "created": datetime.now(UTC).isoformat(timespec="seconds"),
        "wall_seconds": round(time.monotonic() - started, 1),
    }
    (folder / "prepare.json").write_text(json.dumps(record, indent=1) + "\n")
