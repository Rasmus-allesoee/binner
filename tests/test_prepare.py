"""`binbench prepare` against a fake CAMI Swift store and a synthetic three-sample site.

The download, checksum, truth and depth-merging parts run everywhere. The end-to-end
test also needs strobealign, samtools and pigz (the `prep` environment); it is
skipped when they are not on the PATH. Run it with, for example,
`PATH="$PWD/.pixi/envs/prep/bin:$PATH" pixi run pytest tests/test_prepare.py`.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import shutil
import tarfile
import threading
import urllib.parse
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import numpy as np
import pytest

from binbench import prepare
from binbench.cli import main as binbench_main
from binbench.metrics import evaluate
from binbench.prepare import ChecksumError, Site
from binbench.truth import load_truth

STAMP = "2017.12.04_18.45.54"


class FakeSwift:
    """Plain objects, segmented (dynamic large) objects and paged container listings."""

    def __init__(self) -> None:
        self.objects: dict[str, bytes] = {}
        self.manifests: dict[str, str] = {}
        self.wrong_hash: set[str] = set()  # objects whose listed MD5 is wrong
        self.corrupt_once: set[str] = set()  # objects served damaged on the first GET
        self.page_size = 2

    def put(self, path: str, data: bytes) -> None:
        self.objects[path] = data

    def put_segmented(self, path: str, data: bytes, segment: int) -> None:
        container, rest = path.split("/", 1)
        prefix = f"{rest}/1519203549.688000/{len(data)}/{segment}/"
        for i in range(0, len(data), segment):
            self.put(f"{container}_segments/{prefix}{i // segment:08d}", data[i : i + segment])
        self.manifests[path] = f"{container}_segments/{prefix}"

    def md5(self, path: str) -> str:
        digest = hashlib.md5(self.objects[path]).hexdigest()
        return "0" * 32 if path in self.wrong_hash else digest

    def listing(self, container: str, prefix: str, marker: str) -> list[dict]:
        names = sorted(
            p.split("/", 1)[1]
            for p in self.objects
            if p.startswith(f"{container}/{prefix}") and p.split("/", 1)[1] > marker
        )[: self.page_size]
        return [
            {"name": n, "bytes": len(self.objects[f"{container}/{n}"]),
             "hash": self.md5(f"{container}/{n}")}
            for n in names
        ]  # fmt: skip


@pytest.fixture
def swift(monkeypatch):
    store = FakeSwift()

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):  # keep test output quiet
            pass

        def _respond(self, body: bool) -> None:
            url = urllib.parse.urlsplit(self.path)
            path = urllib.parse.unquote(url.path).removeprefix("/swift/v1/")
            query = dict(urllib.parse.parse_qsl(url.query, keep_blank_values=True))
            if path.endswith("/") and query.get("format") == "json":
                data = json.dumps(
                    store.listing(
                        path.rstrip("/"), query.get("prefix", ""), query.get("marker", "")
                    )
                ).encode()
                headers = {"Content-Type": "application/json"}
            elif path in store.manifests:
                parts = sorted(p for p in store.objects if p.startswith(store.manifests[path]))
                data = b"".join(store.objects[p] for p in parts)
                headers = {"X-Object-Manifest": store.manifests[path], "ETag": '"manifest"'}
            elif path in store.objects:
                data = store.objects[path]
                headers = {"ETag": store.md5(path)}
                if body and path in store.corrupt_once:
                    store.corrupt_once.discard(path)
                    data = bytes([data[0] ^ 1]) + data[1:]
            else:
                self.send_error(404)
                return
            self.send_response(200)
            for key, value in headers.items():
                self.send_header(key, value)
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            if body:
                self.wfile.write(data)

        def do_GET(self):
            self._respond(body=True)

        def do_HEAD(self):
            self._respond(body=False)

    server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    monkeypatch.setattr(prepare, "RETRY_WAIT", 0.0)
    store.base = f"http://127.0.0.1:{server.server_address[1]}/swift/v1"
    yield store
    server.shutdown()


# --- A synthetic site: three genomes, three samples ------------------------------

GENOMES = {"g1": 0.35, "g2": 0.50, "g3": 0.65}  # GC fraction
DEPTHS = {1: {"g1": 20.0, "g2": 6.0}, 2: {"g1": 4.0, "g3": 15.0}, 3: {"g2": 10.0, "g3": 3.0}}
GENOME_BP, CONTIG_BP = 9000, 3000


def _gz(text: str) -> bytes:
    return gzip.compress(text.encode())


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def make_site(store: FakeSwift, segment: int = 10_000) -> Site:
    """Put a CAMI-shaped site into the store; every sample holds two of three genomes."""
    rng = np.random.default_rng(3)
    seqs = {
        g: "".join(
            rng.choice(list("ACGT"), GENOME_BP, p=[(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2])
        )
        for g, gc in GENOMES.items()
    }
    for sample, depths in DEPTHS.items():
        folder = f"CAMI_Toy/short_read/{STAMP}_sample_{sample}"
        fasta, mapping = [], ["#anonymous_contig_id\tgenome_id\ttax_id\tcontig_id\tnumber_reads"
                              "\tstart_position\tend_position"]  # fmt: skip
        n = 0
        for genome in depths:
            for start in range(0, GENOME_BP, CONTIG_BP):
                seq = seqs[genome][start : start + CONTIG_BP]
                fasta.append(f">S{sample}C{n}")
                fasta += [seq[i : i + 60] for i in range(0, len(seq), 60)]
                mapping.append(
                    f"S{sample}C{n}\t{genome}\t1\tREF.1\t9\t{start + 1}\t{start + CONTIG_BP}"
                )
                n += 1
        reads = io.StringIO()
        pair = 0
        for genome, depth in depths.items():
            for _ in range(int(depth * GENOME_BP / 300)):
                at = int(rng.integers(0, GENOME_BP - 270))
                one, two = seqs[genome][at : at + 150], _revcomp(seqs[genome][at + 120 : at + 270])
                for mate, read in ((1, one), (2, two)):
                    reads.write(f"@S{sample}R{pair}/{mate}\n{read}\n+\n{'I' * 150}\n")
                pair += 1
        store.put(f"{folder}/contigs/anonymous_gsa.fasta.gz", _gz("\n".join(fasta) + "\n"))
        store.put(f"{folder}/contigs/gsa_mapping.tsv.gz", _gz("\n".join(mapping) + "\n"))
        store.put_segmented(f"{folder}/reads/anonymous_reads.fq.gz", _gz(reads.getvalue()), segment)
    return Site("toy", "CAMI_Toy", STAMP, (1, 2, 3), mam=True, bams=True)


# --- Downloads -------------------------------------------------------------------


def test_fetch_checks_md5_and_retries(swift, tmp_path):
    swift.put("C/a.gz", b"hello" * 100)
    meta = prepare.fetch(f"{swift.base}/C/a.gz", tmp_path / "a.gz")
    assert (tmp_path / "a.gz").read_bytes() == b"hello" * 100 and meta["bytes"] == 500
    swift.corrupt_once.add("C/a.gz")  # damaged once, then fine: the retry succeeds
    prepare.fetch(f"{swift.base}/C/a.gz", tmp_path / "b.gz")
    assert (tmp_path / "b.gz").read_bytes() == b"hello" * 100
    swift.wrong_hash.add("C/a.gz")  # never matches: fails after the retries
    with pytest.raises(ChecksumError):
        prepare.fetch(f"{swift.base}/C/a.gz", tmp_path / "c.gz")
    assert not (tmp_path / "c.gz").exists()


def test_segmented_download_reassembles_and_checks_each_segment(swift, tmp_path):
    data = bytes(range(256)) * 400  # 102,400 bytes -> 11 segments of 10,000
    swift.put_segmented("C/reads.fq.gz", data, 10_000)
    total, parts = prepare.segments(f"{swift.base}/C/reads.fq.gz", swift.base)
    assert total == len(data) and len(parts) == 11  # listed over six pages of two
    assert [p["offset"] for p in parts[:3]] == [0, 10_000, 20_000]
    second = swift.manifests["C/reads.fq.gz"] + "00000001"
    swift.corrupt_once.add(second)
    meta = prepare.fetch_segmented(f"{swift.base}/C/reads.fq.gz", tmp_path / "r.gz", swift.base, 3)
    assert (tmp_path / "r.gz").read_bytes() == data and len(meta["segments"]) == 11
    swift.wrong_hash.add(second)
    with pytest.raises(ChecksumError):
        prepare.fetch_segmented(f"{swift.base}/C/reads.fq.gz", tmp_path / "s.gz", swift.base, 2)


# --- Truth and depth -------------------------------------------------------------


def _assembly(tmp_path: Path, fasta: str, mapping: str) -> tuple[Path, Path]:
    a, m = tmp_path / "gsa.fasta.gz", tmp_path / "map.tsv.gz"
    a.write_bytes(_gz(fasta))
    m.write_bytes(_gz("#anonymous_contig_id\tgenome_id\tstart_position\tend_position\n" + mapping))
    return a, m


def test_unpack_assembly_writes_truth_and_checks_it(tmp_path):
    a, m = _assembly(tmp_path, ">S6C0\nACGT\nAC\n>S6C1\nGG\n", "S6C1\tg2\t5\t6\nS6C0\tg1\t1\t6\n")
    fasta, truth = io.BytesIO(), io.StringIO()
    counts = prepare.unpack_assembly(a, 6, prepare.read_mapping(m), [fasta], truth)
    assert counts == {"contigs": 2, "bp": 8}
    assert truth.getvalue() == "S6C0\tg1\t6\nS6C1\tg2\t2\n"
    assert fasta.getvalue() == b">S6C0\nACGT\nAC\n>S6C1\nGG\n"
    bad = {
        "length": (">S6C0\nACGT\n", "S6C0\tg1\t1\t6\n"),
        "unmapped": (">S6C0\nACGT\n>S6C9\nA\n", "S6C0\tg1\t1\t4\n"),
        "missing": (">S6C0\nACGT\n", "S6C0\tg1\t1\t4\nS6C1\tg1\t1\t4\n"),
        "prefix": (">S7C0\nACGT\n", "S7C0\tg1\t1\t4\n"),
    }
    for fasta_text, mapping_text in bad.values():
        a, m = _assembly(tmp_path, fasta_text, mapping_text)
        with pytest.raises(ValueError):
            prepare.unpack_assembly(a, 6, prepare.read_mapping(m), [], io.StringIO())


def test_read_mapping_rejects_other_formats(tmp_path):
    path = tmp_path / "m.tsv"
    path.write_text("contig_id\tgenome_id\nc1\tg1\n")
    with pytest.raises(ValueError, match="unexpected header"):
        prepare.read_mapping(path)


def test_merge_depth_checks_contig_order(tmp_path):
    (tmp_path / "a.tsv").write_text("c1\t1.5\nc2\t0.000000\n")
    (tmp_path / "b.tsv").write_text("c1\t2\nc2\t3\n")
    columns = [("S1", tmp_path / "a.tsv"), ("S2", tmp_path / "b.tsv")]
    prepare.merge_depth(["c1", "c2"], columns, tmp_path / "depth.tsv")
    assert (
        tmp_path / "depth.tsv"
    ).read_text() == "contig_id\tS1\tS2\nc1\t1.5\t2\nc2\t0.000000\t3\n"
    (tmp_path / "b.tsv").write_text("c2\t3\nc1\t2\n")
    with pytest.raises(ValueError, match="expected 'c1'"):
        prepare.merge_depth(["c1", "c2"], columns, tmp_path / "depth.tsv")
    (tmp_path / "b.tsv").write_text("c1\t2\nc2\t3\nc3\t1\n")
    with pytest.raises(ValueError, match="more lines"):
        prepare.merge_depth(["c1", "c2"], columns, tmp_path / "depth.tsv")


def test_sites_and_cli(monkeypatch):
    assert prepare.SITES["oral"].mam_id == "cami2-oral-mam-s6"
    assert sum(len(s.samples) for s in prepare.SITES.values()) == 49
    assert [n for n, s in prepare.SITES.items() if s.mam] == ["oral", "gastrointestinal", "skin"]
    monkeypatch.delenv("BINNER_BUCKET", raising=False)
    with pytest.raises(SystemExit):
        binbench_main(["prepare", "--site", "mars"])
    with pytest.raises(SystemExit, match="--upload and --mirror-reads need"):
        binbench_main(["prepare", "--site", "oral", "--upload"])


# --- End to end, with the real tools ------------------------------------------------

TOOLS = all(shutil.which(t) for t in ("strobealign", "samtools", "pigz"))


@pytest.mark.skipif(not TOOLS, reason="needs strobealign, samtools and pigz (prep environment)")
def test_prepare_site_end_to_end(swift, tmp_path):
    site = make_site(swift)
    out = tmp_path / "datasets"
    done = prepare.prepare_site(
        site, out_root=out, work_root=tmp_path / "work", threads=2, parallel_samples=2,
        segment_streams=2, base=swift.base, commit="abc",
    )  # fmt: skip
    assert [d.name for d in done] == ["cami2-toy-mam-s1", "cami2-toy"]
    assert not (tmp_path / "work" / "toy").exists()  # scratch space is removed

    multi, mam = out / "cami2-toy", out / "cami2-toy-mam-s1"
    record = json.loads((multi / "prepare.json").read_text())
    assert record["contigs"] == 18 and record["genomes"] == 3 and record["bp"] == 54_000
    assert record["split_separator"] == "C" and record["binner_commit"] == "abc"
    for name, meta in record["outputs"].items():
        assert hashlib.sha256((multi / name).read_bytes()).hexdigest() == meta["sha256"]
    assert {"bam/S1.bam", "bam/S1.bam.bai", "bam/S3.bam"} <= set(record["outputs"])
    assert len(record["inputs"]["S3"]["reads"]["segments"]) >= 2
    with gzip.open(multi / "contigs.fna.gz", "rt") as handle:
        assert sum(line.startswith(">") for line in handle) == 18

    # Multi-split truth scores per sample: a perfect binning recovers every genome
    # in every sample it is in (3 distinct genomes, 6 genome-sample pairs).
    truth = load_truth(multi / "truth.tsv")
    perfect = {c: g for c, g in truth.contig_genome.items()}
    report = evaluate(perfect, truth, split_separator="C")
    assert report["nc"] == 3 and report["nc_genome_sample_pairs"] == 6

    # MAM: sample 1's assembly (g1, g2) with all three samples mapped to it. Sample 3
    # holds g2 at depth 10 and no g1, so its column separates the two genomes.
    record = json.loads((mam / "prepare.json").read_text())
    assert record["contigs"] == 6 and record["genomes"] == 2 and record["split_separator"] is None
    assert set(record["inputs"]) == {"S1", "S2", "S3"} and "assembly" not in record["inputs"]["S3"]
    rows = (mam / "depth.tsv").read_text().splitlines()
    assert rows[0] == "contig_id\tS1\tS2\tS3" and len(rows) == 7
    genome_of = dict(
        line.split("\t")[:2] for line in (mam / "truth.tsv").read_text().splitlines()[1:]
    )
    for row in rows[1:]:
        contig, s1, _, s3 = row.split("\t")
        if genome_of[contig] == "g2":
            assert 5 < float(s3) < 15 and 2 < float(s1) < 10
        else:
            assert float(s3) < 0.5 and float(s1) > 10


# --- Split-contig depth for SemiBin2 ------------------------------------------------


def fake_bucket(monkeypatch, root: Path) -> str:
    """Route prepare.gcs_cp to a local folder standing in for gs://fake."""

    def local(path: str) -> Path:
        return (
            root / path.removeprefix("gs://fake/") if path.startswith("gs://fake/") else Path(path)
        )

    def cp(src: str, dest: str, *, recursive: bool = False) -> None:
        source, target = local(src), local(dest)
        if dest.endswith("/"):
            target.mkdir(parents=True, exist_ok=True)
            target = target / source.name
        target.parent.mkdir(parents=True, exist_ok=True)
        if recursive:
            shutil.copytree(source, target, dirs_exist_ok=True)
        else:
            shutil.copy(source, target)

    monkeypatch.setattr(prepare, "gcs_cp", cp)
    return "gs://fake"


def test_split_contigs_follows_semibin2(tmp_path):
    src = tmp_path / "c.fna.gz"
    src.write_bytes(_gz(">S1C0 extra words\nACGTA\nCG\n>S1C1\nTTTT\n"))
    halves = prepare.split_contigs(src, tmp_path / "split.fna")
    assert halves == {"S1C0_1": 3, "S1C0_2": 4, "S1C1_1": 2, "S1C1_2": 2}
    assert (tmp_path / "split.fna").read_text().split() == [
        ">S1C0_1", "ACG", ">S1C0_2", "TACG", ">S1C1_1", "TT", ">S1C1_2", "TT",
    ]  # fmt: skip
    (tmp_path / "one.fna").write_text(">S1C9\nA\n")
    with pytest.raises(ValueError, match="too short"):
        prepare.split_contigs(tmp_path / "one.fna", tmp_path / "x.fna")


def test_compress_checked_depth_checks_order(tmp_path):
    halves = {"a_1": 10, "a_2": 20}
    (tmp_path / "ok.tsv").write_text("a_1\t2.0\na_2\t0.5\n")
    assert prepare.compress_checked_depth(tmp_path / "ok.tsv", halves, tmp_path / "ok.gz") == 30.0
    assert gzip.decompress((tmp_path / "ok.gz").read_bytes()) == b"a_1\t2.0\na_2\t0.5\n"
    (tmp_path / "swapped.tsv").write_text("a_2\t2.0\na_1\t0.5\n")
    with pytest.raises(ValueError, match="expected 'a_1'"):
        prepare.compress_checked_depth(tmp_path / "swapped.tsv", halves, tmp_path / "s.gz")
    (tmp_path / "short.tsv").write_text("a_1\t2.0\n")
    with pytest.raises(ValueError, match="fewer lines"):
        prepare.compress_checked_depth(tmp_path / "short.tsv", halves, tmp_path / "f.gz")
    assert not (tmp_path / "s.gz").exists() and not (tmp_path / "f.gz").exists()


def test_dataset_contigs_fetches_from_the_bucket_and_checks(tmp_path, monkeypatch):
    bucket = fake_bucket(monkeypatch, tmp_path / "bucket")
    stored = tmp_path / "bucket" / "binner" / "datasets" / "d"
    stored.mkdir(parents=True)
    (stored / "contigs.fna.gz").write_bytes(_gz(">S1C0\nACGT\n"))
    digest = hashlib.sha256((stored / "contigs.fna.gz").read_bytes()).hexdigest()
    (stored / "prepare.json").write_text(
        json.dumps({"outputs": {"contigs.fna.gz": {"sha256": digest}}})
    )
    out = tmp_path / "data"
    with pytest.raises(SystemExit, match="no bucket"):
        prepare.dataset_contigs("d", out, None)
    contigs, record = prepare.dataset_contigs("d", out, bucket)
    assert contigs == out / "d" / "contigs.fna.gz" and contigs.exists()
    contigs.write_bytes(_gz(">S1C0\nACGA\n"))
    with pytest.raises(ChecksumError):
        prepare.dataset_contigs("d", out, bucket)


def test_split_depth_cli_guards(monkeypatch):
    monkeypatch.delenv("BINNER_BUCKET", raising=False)
    with pytest.raises(SystemExit, match="need --bucket"):
        binbench_main(["prepare", "--site", "oral", "--split-depth", "--mirror-reads"])
    with pytest.raises(SystemExit, match="with --split-depth only"):
        binbench_main(["prepare", "--site", "oral", "--mirror-reads", "--bucket", "gs://x"])


@pytest.mark.skipif(not TOOLS, reason="needs strobealign, samtools and pigz (prep environment)")
def test_add_split_depth_end_to_end(swift, tmp_path, monkeypatch):
    site = make_site(swift)
    out = tmp_path / "datasets"
    prepare.prepare_site(
        site, out_root=out, work_root=tmp_path / "work", threads=2, parallel_samples=2,
        segment_streams=2, base=swift.base,
    )  # fmt: skip
    bucket = fake_bucket(monkeypatch, tmp_path / "bucket")
    done = prepare.add_split_depth(
        site, out_root=out, work_root=tmp_path / "work", threads=2, parallel_samples=2,
        bucket=bucket, upload=True, mirror_reads=True, base=swift.base, commit="def",
    )  # fmt: skip
    assert [d.name for d in done] == ["cami2-toy", "cami2-toy-mam-s1"]
    assert not (tmp_path / "work" / "toy-split").exists()

    for folder, contigs in ((out / "cami2-toy", 18), (out / "cami2-toy-mam-s1", 6)):
        record = json.loads((folder / "split_depth.json").read_text())
        assert record["halves"] == 2 * contigs and record["binner_commit"] == "def"
        assert sorted(record["outputs"]) == [f"split_depth/S{s}.tsv.gz" for s in (1, 2, 3)]
        assert "-R 6" in record["commands"]["split-depth"]
        for name, meta in record["outputs"].items():
            assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == meta["sha256"]
            uploaded = tmp_path / "bucket" / "binner" / "datasets" / folder.name / name
            assert uploaded.read_bytes() == (folder / name).read_bytes()
        assert (
            tmp_path / "bucket" / "binner" / "datasets" / folder.name / "split_depth.json"
        ).exists()

    # Every half of every contig, in reference order, with the depth of its genome:
    # in the MAM target (sample 1: g1, g2), sample 3 holds g2 at depth 10 and no g1.
    mam = out / "cami2-toy-mam-s1"
    genome_of = dict(
        line.split("\t")[:2] for line in (mam / "truth.tsv").read_text().splitlines()[1:]
    )
    rows = gzip.decompress((mam / "split_depth" / "S3.tsv.gz").read_bytes()).decode().splitlines()
    with gzip.open(mam / "contigs.fna.gz", "rt") as handle:
        names = [line[1:].strip() for line in handle if line.startswith(">")]
    assert [r.split("\t")[0] for r in rows] == [f"{n}_{h}" for n in names for h in (1, 2)]
    for row in rows:
        half, depth = row.split("\t")
        if genome_of[half[:-2]] == "g2":
            assert 5 < float(depth) < 15
        else:
            assert float(depth) < 0.5

    # The mirror holds each checked read file and its record.
    mirror = tmp_path / "bucket" / "binner" / "reads" / "toy"
    for s in (1, 2, 3):
        meta = json.loads((mirror / f"S{s}.json").read_text())
        data = (mirror / f"S{s}.fq.gz").read_bytes()
        assert hashlib.sha256(data).hexdigest() == meta["sha256"] and len(data) == meta["bytes"]
        assert meta["mirror"] == f"gs://fake/binner/reads/toy/S{s}.fq.gz"


# --- CAMI II challenge data sets from CAMI's PUBLISSO archive (E064) -------------------


class FakeArchive:
    """Files served by path, with byte-flip damage on the first GET of chosen paths."""

    def __init__(self) -> None:
        self.files: dict[str, bytes] = {}
        self.corrupt_once: set[str] = set()


@pytest.fixture
def archive(monkeypatch):
    store = FakeArchive()

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def do_GET(self):
            path = urllib.parse.unquote(urllib.parse.urlsplit(self.path).path).lstrip("/")
            if path not in store.files:
                self.send_error(404)
                return
            data = store.files[path]
            if path in store.corrupt_once:
                store.corrupt_once.discard(path)
                data = data[:100] + bytes([data[100] ^ 1]) + data[101:]
            self.send_response(200)
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)

    server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    monkeypatch.setattr(prepare, "RETRY_WAIT", 0.0)
    store.base = f"http://127.0.0.1:{server.server_address[1]}/data"
    yield store
    server.shutdown()


def _tar_gz(members: dict[str, bytes]) -> bytes:
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return buffer.getvalue()


def make_archive_site(store: FakeArchive) -> prepare.ArchiveSite:
    """A marine-shaped archive: the toy site's three samples as per-sample tarballs."""
    swift = FakeSwift()
    make_site(swift)
    site = prepare.ArchiveSite("sea", "sea", "seaCAMI2", (1, 2, 3))
    folder = "simulation_short_read"
    md5 = []

    def put(kind: str, members: dict[str, bytes]) -> None:
        data = _tar_gz(members)
        store.files[f"data/{site.key(kind)}"] = data
        md5.append(f"{hashlib.md5(data).hexdigest()}  {site.key(kind)}")

    setup = {f"{folder}/{n}": f"{n} of the toy\n".encode() for n in prepare.SETUP_MEMBERS}
    setup |= {f"{folder}/taxonomic_profile_{s}.txt": b"@SampleID:\n" for s in site.samples}
    setup[f"{folder}/anonymous_gsa_pooled.fasta.gz"] = _gz(">P0\nACGT\n")
    buffer = io.BytesIO()  # CAMI's marine setup lists genome_to_id.tsv twice
    with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
        for name, payload in [*setup.items(), (f"{folder}/genome_to_id.tsv", b"second copy\n")]:
            info = tarfile.TarInfo(name)
            info.size = len(payload)
            tar.addfile(info, io.BytesIO(payload))
        link = tarfile.TarInfo(f"{folder}/genome_to_id.tsv")  # and once more, as a link
        link.type, link.linkname = tarfile.LNKTYPE, f"{folder}/metadata.tsv"
        tar.addfile(link)
    data = buffer.getvalue()
    store.files[f"data/{site.key('setup')}"] = data
    md5.append(f"{hashlib.md5(data).hexdigest()}  {site.key('setup')}")
    for s in site.samples:
        src = f"CAMI_Toy/short_read/{STAMP}_sample_{s}"
        stamp = f"{folder}/2018.08.15_09.49.32_sample_{s}"
        put(f"sample_{s}_contigs", {
            f"{stamp}/contigs/anonymous_gsa.fasta.gz":
                swift.objects[f"{src}/contigs/anonymous_gsa.fasta.gz"],
            f"{stamp}/contigs/gsa_mapping.tsv.gz":
                swift.objects[f"{src}/contigs/gsa_mapping.tsv.gz"],
        })  # fmt: skip
        manifest = swift.manifests[f"{src}/reads/anonymous_reads.fq.gz"]
        parts = sorted(p for p in swift.objects if p.startswith(manifest))
        put(f"sample_{s}_reads", {f"{stamp}/reads/anonymous_reads.fq.gz":
                                  b"".join(swift.objects[p] for p in parts)})  # fmt: skip
    store.files["data/md5sums.txt"] = ("\n".join(md5) + "\n").encode()
    return site


def archive_bucket(monkeypatch, root: Path) -> str:
    bucket = fake_bucket(monkeypatch, root)
    monkeypatch.setattr(prepare, "gcs_exists",
                        lambda path: (root / path.removeprefix("gs://fake/")).exists())  # fmt: skip
    return bucket


def test_fetch_tar_members_checks_md5_and_extracts(archive, tmp_path):
    site = make_archive_site(archive)
    md5s = prepare.read_md5sums(archive.base)
    assert set(md5s) == {site.key(k) for k in ("setup", "sample_1_contigs", "sample_1_reads",
                                               "sample_2_contigs", "sample_2_reads",
                                               "sample_3_contigs", "sample_3_reads")}  # fmt: skip
    url, md5 = site.url(archive.base, "sample_2_contigs"), md5s[site.key("sample_2_contigs")]
    archive.corrupt_once.add(f"data/{site.key('sample_2_contigs')}")
    dest = tmp_path / "gsa.fasta.gz"
    meta = prepare.fetch_tar_members(url, md5, {"/contigs/anonymous_gsa.fasta.gz": dest},
                                     keep=tmp_path / "kept.tar.gz")  # fmt: skip
    member = meta["members"]["/contigs/anonymous_gsa.fasta.gz"]
    assert member["sha256"] == hashlib.sha256(dest.read_bytes()).hexdigest()
    assert gzip.decompress(dest.read_bytes()).startswith(b">S2C0")
    assert hashlib.md5((tmp_path / "kept.tar.gz").read_bytes()).hexdigest() == md5
    with pytest.raises(ChecksumError, match="does not match"):
        prepare.fetch_tar_members(url, "0" * 32,
                                  {"/contigs/anonymous_gsa.fasta.gz": tmp_path / "x"})  # fmt: skip
    assert not (tmp_path / "x").exists()
    with pytest.raises(ValueError, match="no member ends with"):
        prepare.fetch_tar_members(url, md5, {"/contigs/missing.tsv": tmp_path / "y"})


@pytest.mark.skipif(not shutil.which("pigz"), reason="needs pigz (prep environment)")
def test_prepare_archive_site_end_to_end_and_resume(archive, tmp_path, monkeypatch):
    site = make_archive_site(archive)
    bucket = archive_bucket(monkeypatch, tmp_path / "bucket")
    out = tmp_path / "data"
    folder = prepare.prepare_archive_site(
        site, out_root=out, work_root=tmp_path / "work", threads=2, parallel_samples=2,
        bucket=bucket, upload=True, mirror_reads=True, base=archive.base, commit="e64",
    )  # fmt: skip
    assert folder == out / "cami2-sea" and not (tmp_path / "work" / "sea").exists()
    record = json.loads((folder / "prepare.json").read_text())
    assert record["contigs"] == 18 and record["genomes"] == 3 and record["bp"] == 54_000
    assert record["depth_samples"] == ["S1", "S2", "S3"] and record["split_separator"] == "C"
    for name, meta in record["outputs"].items():
        assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == meta["sha256"]
    assert {"setup/metadata.tsv", "setup/taxonomic_profile_3.txt",
            "mappings/S2.gsa_mapping.tsv.gz"} <= set(record["outputs"])  # fmt: skip
    assert (folder / "setup" / "genome_to_id.tsv").read_text() == "second copy\n"
    member = record["setup"]["members"]["/genome_to_id.tsv"]
    first = hashlib.sha256(b"genome_to_id.tsv of the toy\n").hexdigest()
    assert member["superseded"][0]["sha256"] == first
    assert record["setup"]["links_skipped"][0]["to"].endswith("/metadata.tsv")
    truth = load_truth(folder / "truth.tsv")
    report = evaluate(dict(truth.contig_genome), truth, split_separator="C")
    assert report["nc"] == 3 and report["nc_genome_sample_pairs"] == 6

    stored = tmp_path / "bucket" / "binner"
    assert (stored / "datasets" / "cami2-sea" / "prepare.json").exists()
    assert (stored / "datasets" / "cami2-sea" / "setup" / "metadata.tsv").exists()
    assert (stored / "datasets" / "cami2-sea" / "sources" / "seaCAMI2_setup.tar.gz").exists()
    for s in site.samples:
        reads = stored / "reads" / "sea" / f"S{s}.fq.gz"
        rec = json.loads((stored / "reads" / "sea" / f"S{s}.json").read_text())
        assert rec["sha256"] == hashlib.sha256(reads.read_bytes()).hexdigest()
        assert gzip.decompress(reads.read_bytes()).startswith(f"@S{s}R0/1".encode())

    # A second run (a preempted job resumed) downloads nothing that is done.
    (stored / "reads" / "sea" / "S2.json").unlink()
    archive.files[f"data/{site.key('setup')}"] = b"gone"  # would fail if fetched again
    prepare.prepare_archive_site(
        site, out_root=tmp_path / "again", work_root=tmp_path / "work", threads=2,
        bucket=bucket, upload=True, mirror_reads=True, base=archive.base,
    )  # fmt: skip
    assert not (tmp_path / "again" / "cami2-sea").exists()
    assert (stored / "reads" / "sea" / "S2.json").exists()


@pytest.mark.skipif(not TOOLS, reason="needs strobealign, samtools and pigz (prep environment)")
def test_archive_split_depth_reads_the_mirror(archive, tmp_path, monkeypatch):
    site = make_archive_site(archive)
    bucket = archive_bucket(monkeypatch, tmp_path / "bucket")
    out = tmp_path / "data"
    prepare.prepare_archive_site(
        site, out_root=out, work_root=tmp_path / "work", threads=2, bucket=bucket,
        upload=True, mirror_reads=True, base=archive.base,
    )  # fmt: skip
    shutil.rmtree(out)  # the split step fetches the dataset from the bucket
    with pytest.raises(ValueError, match="reads the mirror"):
        prepare.add_split_depth(site, out_root=out, work_root=tmp_path / "work", threads=2,
                                bucket=bucket, mirror_reads=True)  # fmt: skip
    done = prepare.add_split_depth(site, out_root=out, work_root=tmp_path / "work", threads=2,
                                   bucket=bucket, upload=True)  # fmt: skip
    assert [d.name for d in done] == ["cami2-sea"]
    record = json.loads((out / "cami2-sea" / "split_depth.json").read_text())
    assert record["halves"] == 36 and set(record["mapped_bp_estimate"]) == {"S1", "S2", "S3"}
    assert record["inputs"]["S1"]["mirror"] == f"{bucket}/binner/reads/sea/S1.fq.gz"
    reads = tmp_path / "bucket" / "binner" / "reads" / "sea" / "S3.fq.gz"
    reads.write_bytes(_gz("@x/1\nA\n+\nI\n"))  # a damaged mirror copy is refused
    with pytest.raises(ChecksumError, match="differs from its record"):
        prepare.mirrored_reads(bucket, "sea", 3, tmp_path / "S3.fq.gz")


def test_archive_cli_guards(monkeypatch):
    assert prepare.ARCHIVE_SITES["marine"].key("sample_0_reads") == (
        "marine/short_read/marmgCAMI2_sample_0_reads.tar.gz"
    )
    monkeypatch.delenv("BINNER_BUCKET", raising=False)
    with pytest.raises(SystemExit, match="apart from the toy human sites"):
        binbench_main(["prepare", "--site", "marine", "--site", "oral"])
    with pytest.raises(SystemExit, match="mirror it first"):
        binbench_main(["prepare", "--site", "marine", "--split-depth", "--mirror-reads",
                       "--bucket", "gs://x"])  # fmt: skip
    with pytest.raises(SystemExit, match="split depth needs"):
        binbench_main(["prepare", "--site", "marine", "--split-depth"])
