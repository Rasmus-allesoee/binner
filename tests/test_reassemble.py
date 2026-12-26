"""Per-bin reassembly (binner.reassemble, E077): reads tables, pair selection, the choice."""

from __future__ import annotations

import random
import shutil
from pathlib import Path

import pytest

from binner import reassemble as ra
from binner.io import read_fasta
from binner.pipeline import Config, run

READ = "ACGTTGCAAGCT" * 10  # 120 bp


def sam(q: str, flag: int, rname: str, nm: int, mapq: int = 60) -> str:
    mapped = rname != "*"
    fields = [q, str(flag | (0 if mapped else 4)), rname, "1", str(mapq if mapped else 0),
              "120M" if mapped else "*", "=", "1", "0", READ, "I" * len(READ)]  # fmt: skip
    return "\t".join(fields) + (f"\tNM:i:{nm}\tAS:i:100" if mapped else "") + "\n"


def pair(q: str, r1: str, nm1: int, r2: str, nm2: int) -> str:
    return sam(q, 1 | 0x40, r1, nm1) + sam(q, 1 | 0x80 | 16, r2, nm2)


def test_reads_table_takes_pairs_or_interleaved_files(tmp_path):
    path = tmp_path / "reads.tsv"
    path.write_text("S1\ta_1.fq.gz\ta_2.fq.gz\nS2\tb.fq.gz\n")
    assert ra.read_reads_table(path) == {"S1": ("a_1.fq.gz", "a_2.fq.gz"), "S2": ("b.fq.gz",)}
    path.write_text("S1\ta.fq\nS1\tb.fq\n")
    with pytest.raises(ValueError):
        ra.read_reads_table(path)


def test_split_pairs_keeps_a_pair_once_per_bin_with_its_best_nm(tmp_path):
    lines = (
        "@HD\tVN:1.6\n"
        + pair("p1", "c1", 1, "c2", 4)  # both mates on bin A: one pair, NM 1
        + pair("p2", "c3", 0, "*", 0)  # bin B and an unmapped mate
        + pair("p3", "c9", 0, "c9", 0)  # no bin
        + pair("p4", "c1", 3, "c3", 2)  # one mate on each bin: written to both
    )
    bin_of = {"c1": "A", "c2": "A", "c3": "B"}
    files, pairs, floor = ra.split_pairs(lines.splitlines(keepends=True), bin_of, tmp_path / "p")
    assert pairs == {"A": 2, "B": 2}
    assert floor == 1  # NMs of mapped mates with MAPQ >= 20: 1, 4, 0, 0, 0, 3, 2
    lines_a = Path(files["A"]).read_text().splitlines()
    head = [line + "\n" for line in lines_a if line.startswith("@p")]
    assert head == ["@p1/1 nm=1\n", "@p1/2\n", "@p4/1 nm=3\n", "@p4/2\n"]
    assert lines_a[5] == READ.translate(ra.REVCOMP)[::-1]  # mate 2 back as sequenced


def test_select_pairs_filters_nm_and_thins_reproducibly(tmp_path):
    src = tmp_path / "in.fq"
    with open(src, "w") as fh:
        for i in range(50):
            fh.write(f"@r{i}/1 nm={i % 10}\nA\n+\nI\n@r{i}/2\nC\n+\nI\n")
    a, b = tmp_path / "a.fq", tmp_path / "b.fq"
    assert ra.select_pairs(src, 5, 100, 1, a) == 30  # NM 0-5 of every ten
    assert ra.select_pairs(src, 5, 10, 1, a) == 10
    ra.select_pairs(src, 5, 10, 1, b)
    assert a.read_text() == b.read_text()


def _fakes(com, contig_genome):
    """A mapper that maps 120 pairs to every contig, and an assembler that rebuilds gA whole."""
    genome_seq = {}
    for name, seq in read_fasta(com["contigs"]):
        if name.startswith("S1C"):
            genome_seq.setdefault(contig_genome[name], []).append(seq)

    def mapper(reference, reads, threads):
        for name, _ in read_fasta(reference):
            for i in range(120):
                yield from pair(f"{name}_{i}", name, 0, name, 1).splitlines(keepends=True)

    def assembler(reads, work, threads):
        first = Path(reads).read_text().split("\n", 1)[0][1:].split("_")[0]
        genome = contig_genome[first]
        if genome == "gA":  # every contig of the genome, joined: all eight families
            return ["".join(genome_seq["gA"])]
        return ["ACGT" * 300]  # a poor rebuild: kept out by the markers

    return mapper, assembler


def _truth(com) -> dict[str, str]:
    lines = Path(com["truth"]).read_text().splitlines()[1:]
    return {c: g for c, g, _ in (line.split("\t") for line in lines)}


def test_reassemble_bins_replaces_a_bin_only_when_markers_improve(
    multisplit_community, multisplit_panel, tmp_path
):
    com = multisplit_community
    genome_of = _truth(com)
    s1 = [c for c in genome_of if c.startswith("S1C")]
    gA = [c for c in s1 if genome_of[c] == "gA"]
    gB = [c for c in s1 if genome_of[c] == "gB"]
    binning = {c: "binA" for c in gA[2:]}  # two of gA's marker contigs left out: 75% complete
    binning.update({c: "binB" for c in gB})
    mapper, assembler = _fakes(com, genome_of)
    params = ra.ReassembleParams(min_completeness=50, max_coverage=1000, min_bin_bp=0)
    result, new, stats = ra.reassemble_bins(
        com["contigs"], binning, {"S1": ("r.fq",)}, multisplit_panel, com["panel_path"],
        tmp_path / "w", separator="C", params=params, threads=2, mapper=mapper,
        assembler=assembler,
    )  # fmt: skip
    assert stats["targets"] == 2 and stats["replaced"] == 1
    assert stats["samples"]["S1"]["noise_floor_nm"] == 0
    rebuilt = [c for c, b in result.items() if b == "binA"]
    assert rebuilt == list(new) and all(c.startswith("S1CR") for c in rebuilt)
    assert not set(gA) & set(result)
    assert {c for c, b in result.items() if b == "binB"} == set(gB)
    assert stats["bins"]["binA|S1"]["after"][0] == 100.0
    assert stats["bins"]["binA|S1"]["before"][0] == 75.0
    assert stats["bins"]["binA|S1"]["seconds"] >= 0  # each assembled bin records its time


def test_reassemble_bins_needs_reads_for_every_binned_sample(
    multisplit_community, multisplit_panel, tmp_path
):
    com = multisplit_community
    binning = {c: "b" for c in _truth(com) if c.startswith("S2C")}
    with pytest.raises(ValueError, match="no reads"):
        ra.reassemble_bins(com["contigs"], binning, {"S1": ("r.fq",)}, multisplit_panel,
                           com["panel_path"], tmp_path, separator="C")  # fmt: skip


def test_reassemble_key_is_off_by_default_and_checked():
    default = Config(method="v0")
    assert default.reassemble == "off"
    with pytest.raises(ValueError):
        Config(method="v0", reassemble="all")
    with pytest.raises(ValueError):
        Config(method="v0", reassemble="own", reassemble_max_coverage=0)


def test_v0_run_rebuilds_bins_from_reads(multisplit_community, multisplit_panel, tmp_path,
                                         monkeypatch):  # fmt: skip
    com = multisplit_community
    mapper, assembler = _fakes(com, _truth(com))
    monkeypatch.setattr(ra, "strobealign", mapper)
    monkeypatch.setattr(ra, "spades", assembler)
    reads = tmp_path / "reads.tsv"
    reads.write_text("S1\ts1_1.fq\ts1_2.fq\nS2\ts2.fq\n")
    base = dict(method="v0", min_contig_length=1000, markers="test-panel", knn_k=10,
                leiden_percentiles=(100,), leiden_bandwidths=(0.5, 1.0),
                leiden_resolutions=(0.05, 1.0), singleton_min_bp=5500, min_bin_bp=0,
                multisplit="split-and-cluster")  # fmt: skip
    with pytest.raises(ValueError, match="reads table"):
        run(com["contigs"], com["depth"], Config(**base, reassemble="own"), tmp_path / "x",
            refs_dir=com["root"], separator="C")  # fmt: skip
    with pytest.raises(ValueError, match="reassemble on"):
        run(com["contigs"], com["depth"], Config(**base), tmp_path / "y", refs_dir=com["root"],
            separator="C", reads_path=reads)  # fmt: skip
    out = tmp_path / "out"
    result = run(com["contigs"], com["depth"], Config(**base, reassemble="own"), out,
                 refs_dir=com["root"], separator="C", reads_path=reads)  # fmt: skip
    summary = result.stats["reassemble"]
    assert summary["targets"] >= 1 and "reassemble" in result.stats["seconds"]
    assert (out / "bins-assembled.tsv").exists() and (out / "reassemble.json").exists()
    new = dict(read_fasta(out / "reassembled.fna"))
    binned = set((out / "bins.tsv").read_text().split())
    assert set(new) <= binned
    assert not (out / "reassemble-work").exists()


@pytest.mark.skipif(shutil.which("spades.py") is None or shutil.which("strobealign") is None,
                    reason="needs SPAdes and strobealign (the default environment)")  # fmt: skip
def test_real_tools_rebuild_a_bin_from_simulated_reads(multisplit_community, multisplit_panel,
                                                       tmp_path):  # fmt: skip
    com = multisplit_community
    genome_of = _truth(com)
    contigs = {n: s for n, s in read_fasta(com["contigs"]) if n.startswith("S1C")}
    gA = [c for c in contigs if genome_of[c] == "gA"]
    rng = random.Random(3)
    reads = tmp_path / "s1.fq"
    with open(reads, "w") as fh:  # 30x of 150 bp pairs, 350 bp inserts, no errors
        for c in gA:
            seq = contigs[c]
            for i in range(len(seq) * 30 // 300):
                start = rng.randrange(0, len(seq) - 350)
                frag = seq[start : start + 350]
                r2 = frag[-150:].translate(ra.REVCOMP)[::-1]
                q = "I" * 150
                fh.write(f"@{c}_{i}/1\n{frag[:150]}\n+\n{q}\n@{c}_{i}/2\n{r2}\n+\n{q}\n")
    params = ra.ReassembleParams(min_completeness=50, max_coverage=100, min_bin_bp=0)
    result, new, stats = ra.reassemble_bins(
        com["contigs"], {c: "binA" for c in gA}, {"S1": (str(reads),)}, multisplit_panel,
        com["panel_path"], tmp_path / "w", separator="C", params=params, threads=2,
    )  # fmt: skip
    unit = stats["bins"]["binA|S1"]
    assert stats["samples"]["S1"] == {"noise_floor_nm": 0, "units": 1, "assembled": 1}
    assert unit["pairs"] >= 2000 and unit["after"] is not None
    assert unit["after"][0] == 100.0  # every family of the panel found in the rebuilt contigs
    assert set(result) == (set(new) if unit["replaced"] else set(gA))


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="needs minimap2")
def test_uncovered_keeps_short_contigs_the_rebuild_misses(tmp_path):
    rng = random.Random(9)
    genome = "".join(rng.choice("ACGT") for _ in range(6000))
    other = "".join(rng.choice("ACGT") for _ in range(800))
    short = {"inside": genome[2000:2800], "elsewhere": other}
    assert ra.uncovered(short, [genome], tmp_path / "w") == ["elsewhere"]
    assert ra.uncovered({}, [genome], tmp_path / "w") == []


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="needs minimap2")
def test_a_replaced_bin_keeps_its_uncovered_short_contig(multisplit_community, multisplit_panel,
                                                         tmp_path):  # fmt: skip
    com = multisplit_community
    genome_of = _truth(com)
    rng = random.Random(4)
    short = "".join(rng.choice("ACGT") for _ in range(700))
    contigs = tmp_path / "contigs.fna"
    contigs.write_text(Path(com["contigs"]).read_text() + f">S1C999\n{short}\n")
    gA = [c for c in genome_of if c.startswith("S1C") and genome_of[c] == "gA"]
    binning = {c: "binA" for c in gA[2:]} | {"S1C999": "binA"}
    genome_of["S1C999"] = "gA"
    mapper, assembler = _fakes(com, genome_of)
    params = ra.ReassembleParams(min_completeness=50, max_coverage=1000, min_bin_bp=0)
    result, new, stats = ra.reassemble_bins(
        contigs, binning, {"S1": ("r.fq",)}, multisplit_panel, com["panel_path"],
        tmp_path / "w", separator="C", params=params, threads=2, mapper=mapper,
        assembler=assembler,
    )  # fmt: skip
    assert stats["bins"]["binA|S1"]["replaced"] and stats["bins"]["binA|S1"]["carried"] == 1
    assert result["S1C999"] == "binA" and "S1C999" not in new
    assert not set(gA) & set(result)
