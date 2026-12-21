"""Tests for binner.depth: SAM -> classes, classes files, per-assembly EM, tables, CLI."""

from __future__ import annotations

import gzip
import io
import itertools

import numpy as np
import pytest

from binner.cli import main
from binner.depth import (
    Classes,
    assembly_codes,
    depth_columns,
    half_depth,
    merge_halves,
    merge_tables,
    read_classes,
    sam_classes,
    write_classes,
)

# Two assemblies (S0, S1) with two contigs each; contig indices 0..3 in header order.
HEADER = (
    "@HD\tVN:1.6\tSO:unsorted\n"
    "@SQ\tSN:S0C0\tLN:1000\n@SQ\tSN:S0C1\tLN:2000\n"
    "@SQ\tSN:S1C0\tLN:1000\n@SQ\tSN:S1C1\tLN:500\n"
    "@PG\tID:strobealign\n"
)
SEQ = "A" * 150
QUAL = "I" * 150


def rec(qname, flag, rname, pos, rnext, pnext, as_, seq=SEQ, cigar="150M"):
    qual = QUAL if seq != "*" else "*"
    tag = f"\tNM:i:0\tAS:i:{as_}" if as_ is not None else ""
    return f"{qname}\t{flag}\t{rname}\t{pos}\t0\t{cigar}\t{rnext}\t{pnext}\t0\t{seq}\t{qual}{tag}\n"


def pair(qname, r1, p1, r2, p2, as1, as2, secondary=False, seq=SEQ):
    """A properly paired placement: mate 1 forward at (r1, p1), mate 2 reverse at (r2, p2)."""
    f1, f2 = (99, 147) if not secondary else (355, 403)
    n1 = "=" if r1 == r2 else r2
    n2 = "=" if r1 == r2 else r1
    s = "*" if secondary else seq
    return rec(qname, f1, r1, p1, n1, p2, as1, s) + rec(qname, f2, r2, p2, n2, p1, as2, s)


SAM = HEADER + "".join([
    # t1: unique pair on S0C0.
    pair("t1", "S0C0", 10, "S0C0", 140, 300, 300),
    # t2: tied between S0C0 and S1C0 (two assemblies), and twice on S1C0.
    pair("t2", "S0C0", 20, "S0C0", 150, 290, 300),
    pair("t2", "S1C0", 20, "S1C0", 150, 290, 300, secondary=True),
    pair("t2", "S1C0", 520, "S1C0", 650, 300, 290, secondary=True),
    # t3: a lower-scoring secondary is dropped (tie by alignment score).
    pair("t3", "S0C1", 100, "S0C1", 230, 300, 300),
    pair("t3", "S1C1", 100, "S1C1", 230, 300, 280, secondary=True),
    # t4: mate 2 unmapped -> a single-read class for mate 1.
    rec("t4", 73, "S0C1", 500, "=", 500, 280),
    rec("t4", 133, "S0C1", 500, "=", 500, None, seq="C" * 120, cigar="*"),
    # t5: mates in two assemblies (not paired) -> one single-read class per mate.
    rec("t5", 65, "S0C1", 900, "S1C1", 40, 250),
    rec("t5", 129, "S1C1", 40, "S0C1", 900, 260, seq="G" * 140, cigar="140M"),
    # t6: a supplementary record is ignored; mate lengths from the primaries.
    pair("t6", "S1C1", 10, "S1C1", 200, 300, 300),
    rec("t6", 2147, "S0C0", 700, "=", 700, 100, seq="*", cigar="50S100M"),
    # t7: no primary SEQ (another mapper): lengths from the CIGAR.
    rec("t7", 355, "S1C0", 300, "=", 400, 280, seq="*", cigar="140M10S"),
    rec("t7", 403, "S1C0", 400, "=", 300, 280, seq="*", cigar="5S145M"),
    # t8: wholly unmapped.
    rec("t8", 77, "*", 0, "*", 0, None),
    rec("t8", 141, "*", 0, "*", 0, None),
])  # fmt: skip


def as_dict(cl):
    out = {}
    for k in range(len(cl.bases)):
        s, e = cl.start[k], cl.start[k + 1]
        key = tuple(zip(cl.c1[s:e].tolist(), cl.c2[s:e].tolist(), strict=True))
        out[key] = tuple(cl.bases[k].tolist())
    return out


EXPECTED = {
    ((0, 0),): (150.0, 150.0),  # t1
    ((0, 0), (2, 2), (2, 2)): (150.0, 150.0),  # t2: three placements tied at 590
    # t3 (pair), t4's mate 1 and t5's mate 1 (single reads share the key (c, c)).
    ((1, 1),): (150.0 + 150.0 + 150.0, 150.0),
    ((3, 3),): (140.0 + 150.0, 150.0),  # t5's mate 2 (single) and t6 (pair)
    ((2, 2),): (150.0, 150.0),  # t7: 140M10S and 5S145M
}


def test_sam_classes_definition():
    cl = sam_classes(io.BytesIO(SAM.encode()), "C")
    assert as_dict(cl) == EXPECTED
    st = cl.stats
    assert st["templates"] == 8
    assert st["unmapped_templates"] == 1
    assert st["split_templates"] == 2  # t4 and t5
    assert st["dropped_lower_score"] == 1  # t2's three placements tie at 590; t3 drops 1
    assert st["contigs"] == 4 and st["assemblies"] == 2
    assert st["kept_per_template"]["3"] == 1
    assert cl.names == ["S0C0", "S0C1", "S1C0", "S1C1"]
    assert cl.lengths.tolist() == [1000, 2000, 1000, 500]


def test_kept_placements():
    # t1 1, t2 3, t3 1 (of 2), t4 1, t5 1 (one pair across assemblies), t6 1, t7 1.
    cl = sam_classes(io.BytesIO(SAM.encode()), "C")
    assert cl.stats["kept_placements"] == 9
    assert cl.stats["mapped_records_without_AS"] == 0


@pytest.mark.parametrize("chunk", [1, 37, 200, 1 << 20])
def test_chunk_boundaries_do_not_matter(chunk):
    big = sam_classes(io.BytesIO(SAM.encode()), "C")
    small = sam_classes(io.BytesIO(SAM.encode()), "C", chunk_bytes=chunk)
    assert as_dict(small) == as_dict(big)
    assert small.stats == big.stats


def test_unknown_reference_and_bad_lines():
    bad = HEADER + rec("x", 0, "S9C9", 1, "*", 0, 10)
    with pytest.raises(ValueError, match="not in the header"):
        sam_classes(io.BytesIO(bad.encode()), "C")
    with pytest.raises(ValueError, match="fewer than 11"):
        sam_classes(io.BytesIO((HEADER + "x\t0\tS0C0\n").encode()), "C")
    with pytest.raises(ValueError, match="no @SQ"):
        sam_classes(io.BytesIO(b"x\t0\t*\t0\t0\t*\t*\t0\t0\tA\tI\n"), "C")


def test_assembly_codes_need_blocks():
    assert assembly_codes(["S0C0", "S0C1", "S1C0"], "C").tolist() == [0, 0, 1]
    assert assembly_codes(["a", "b"], None).tolist() == [0, 0]
    with pytest.raises(ValueError, match="one block"):
        assembly_codes(["S0C0", "S1C0", "S0C1"], "C")


def test_classes_file_round_trip(tmp_path):
    cl = sam_classes(io.BytesIO(SAM.encode()), "C")
    path = tmp_path / "s.classes.tsv.gz"
    write_classes(path, cl)
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    assert "150\t150\t0,0,2,2,2,2" in lines
    back = read_classes(path, cl.names, cl.lengths, "C")
    assert as_dict(back) == as_dict(cl)


def em_reference(classes, max_iterations=1000, tolerance=1e-6):
    """A plain-Python per-assembly EM, written from E058's definition."""
    asm = classes.assembly
    n = len(classes.names)
    lengths = classes.lengths.astype(float)
    plain, split, fixed = np.zeros(n), np.zeros(n), np.zeros(n)
    groups, total = [], 0.0
    for k in range(len(classes.bases)):
        b1, b2 = classes.bases[k]
        s, e = classes.start[k], classes.start[k + 1]
        pls = list(zip(classes.c1[s:e], classes.c2[s:e], strict=True))
        for c1, c2 in pls:
            plain[c1] += b1 / len(pls)
            plain[c2] += b2 / len(pls)
        for _, grp in itertools.groupby(pls, key=lambda p: asm[p[0]]):
            grp = list(grp)
            total += b1 + b2
            for c1, c2 in grp:
                split[c1] += b1 / len(grp)
                split[c2] += b2 / len(grp)
            if len(grp) == 1:
                fixed[grp[0][0]] += b1
                fixed[grp[0][1]] += b2
            else:
                groups.append((grp, b1, b2))
    theta = np.where(lengths > 0, split / np.maximum(lengths, 1), 0.0)
    prev = None
    for it in range(1, max_iterations + 1):
        moved = np.zeros(n)
        for grp, b1, b2 in groups:
            w = np.array([np.sqrt(theta[c1] * theta[c2]) for c1, c2 in grp])
            share = w / w.sum() if w.sum() > 0 else np.full(len(grp), 1 / len(grp))
            for (c1, c2), sh in zip(grp, share, strict=True):
                moved[c1] += b1 * sh
                moved[c2] += b2 * sh
        theta = (fixed + moved) / lengths
        if prev is not None and np.abs(moved - prev).sum() / 2 < tolerance * total:
            return plain / lengths, split / lengths, theta, it
        prev = moved
    return plain / lengths, split / lengths, theta, max_iterations


def test_em_matches_reference_and_conserves_bases():
    cl = sam_classes(io.BytesIO(SAM.encode()), "C")
    depth = depth_columns(cl, max_iterations=50, threads=2)
    plain, split, theta, it = em_reference(cl, max_iterations=50)
    np.testing.assert_allclose(depth.plain, plain, rtol=1e-12)
    np.testing.assert_allclose(depth.asm_split, split, rtol=1e-12)
    np.testing.assert_allclose(depth.asm_em, theta, rtol=1e-12)
    assert depth.stats["iterations"] == it
    # Per-assembly: each assembly holding a tied placement gets the read's full bases.
    per_asm = [(depth.asm_em * cl.lengths)[cl.assembly == a].sum() for a in (0, 1)]
    assert np.isclose((depth.plain * cl.lengths).sum(), cl.bases.sum())
    assert sum(per_asm) > cl.bases.sum()


def test_em_resolves_a_tie_by_abundance():
    # Contigs X and Y (one assembly, 1 kb each): X has unique reads, a tie class splits.
    names = ["S0C0", "S0C1"]
    contigs = np.array([0, 0, 1], dtype=np.int32)
    cl = Classes(names, np.array([1000, 1000]), assembly_codes(names, "C"),
                 np.array([[1000.0, 0.0], [1000.0, 0.0]]), np.array([0, 1, 3]), contigs,
                 contigs)  # fmt: skip
    depth = depth_columns(cl, max_iterations=10_000, tolerance=1e-12)
    np.testing.assert_allclose(depth.plain, [1.5, 0.5])
    assert depth.asm_em[0] == pytest.approx(2.0, abs=1e-3)
    assert depth.asm_em[1] == pytest.approx(0.0, abs=1e-3)


def test_em_is_independent_of_threads():
    rng = np.random.default_rng(1)
    names = [f"S{a}C{i}" for a in range(3) for i in range(40)]
    asm = assembly_codes(names, "C")
    bases, start, c1 = [], [0], []
    for _ in range(300):
        a = rng.integers(3)
        m = int(rng.integers(1, 5))
        picks = np.sort(rng.integers(0, 40, size=m) + 40 * a)
        c1.extend(picks.tolist())
        start.append(len(c1))
        bases.append([150.0, 150.0])
    contigs = np.array(c1, dtype=np.int32)
    cl = Classes(names, rng.integers(500, 5000, size=len(names)), asm, np.array(bases),
                 np.array(start), contigs, contigs)  # fmt: skip
    one = depth_columns(cl, threads=1)
    many = depth_columns(cl, threads=4)
    assert np.array_equal(one.asm_em, many.asm_em)
    plain, split, theta, it = em_reference(cl)
    np.testing.assert_allclose(one.asm_em, theta, rtol=1e-9, atol=1e-12)
    assert one.stats["iterations"] == it


def test_cli_sample_and_merge(tmp_path, monkeypatch):
    sam = tmp_path / "a.sam"
    sam.write_text(SAM)
    assert main(["depth", "sample", "--sam", str(sam), "--name", "S0", "--separator", "C",
                 "--out-prefix", str(tmp_path / "out" / "S0")]) == 0  # fmt: skip
    monkeypatch.setattr("sys.stdin", io.TextIOWrapper(io.BytesIO(SAM.encode())))
    assert main(["depth", "sample", "--name", "S1", "--separator", "C",
                 "--out-prefix", str(tmp_path / "out" / "S1")]) == 0  # fmt: skip
    for suffix in ("classes.tsv.gz", "depth.tsv.gz", "json"):
        assert (tmp_path / "out" / f"S0.{suffix}").exists()
    table = tmp_path / "depth.tsv"
    assert main(["depth", "merge", "--out", str(table), str(tmp_path / "out" / "S0.depth.tsv.gz"),
                 str(tmp_path / "out" / "S1.depth.tsv.gz")]) == 0  # fmt: skip
    lines = table.read_text().splitlines()
    assert lines[0] == "contig_id\tS0\tS1\tS0_asm_em\tS1_asm_em"
    assert len(lines) == 5 and lines[1].startswith("S0C0\t")
    from binner.io import read_depth

    assert read_depth(table).values.shape == (4, 4)


def test_merge_rejects_mismatched_contigs(tmp_path):
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    a.write_text("contig_id\tA\tA_asm_em\nX\t1.0\t1.0\n")
    b.write_text("contig_id\tB\tB_asm_em\nY\t1.0\t1.0\n")
    with pytest.raises(ValueError, match="contigs differ"):
        merge_tables([a, b], tmp_path / "t.tsv")
    with pytest.raises(ValueError, match="duplicate"):
        merge_tables([a, a], tmp_path / "t.tsv")


# Halves (E072): each mate's share to the half holding its alignment midpoint (cut len // 2).
# S0C0 (cut 500): t1 300 in half 1; t2's first placement 300 / 3.
# S0C1 (cut 1000): t3 300, t4's mate 1 150, t5's mate 1 150 (midpoint 974), all first half.
# S1C0 (cut 500): t2's placements at 20/150 (first half) and 520/650 (second), 100 each;
#   t7 300 (midpoints 369 and 471).
# S1C1 (cut 250): t5's mate 2 140 (midpoint 109); t6's mate 1 150 (84), mate 2 150 (274).
HALVES = [[400.0, 0.0], [600.0, 0.0], [400.0, 100.0], [290.0, 150.0]]


def test_halves_by_alignment_midpoint_add_up_to_plain():
    cl = sam_classes(io.BytesIO(SAM.encode()), "C", halves=True)
    np.testing.assert_allclose(cl.half_bases, HALVES)
    plain_bases = depth_columns(cl).plain * cl.lengths
    np.testing.assert_allclose(cl.half_bases.sum(axis=1), plain_bases, rtol=1e-12)
    h1, h2 = half_depth(cl)
    np.testing.assert_allclose(h1, [400 / 500, 600 / 1000, 400 / 500, 290 / 250])
    np.testing.assert_allclose(h2, [0.0, 0.0, 100 / 500, 150 / 250])
    plain = sam_classes(io.BytesIO(SAM.encode()), "C")
    assert plain.half_bases is None and as_dict(plain) == as_dict(cl)
    assert plain.stats == cl.stats
    with pytest.raises(ValueError, match="without halves"):
        half_depth(plain)


@pytest.mark.parametrize("chunk", [1, 37, 1 << 20])
def test_halves_ignore_chunk_boundaries(chunk):
    cl = sam_classes(io.BytesIO(SAM.encode()), "C", chunk_bytes=chunk, halves=True)
    np.testing.assert_allclose(cl.half_bases, HALVES)


def test_cli_halves_and_merge(tmp_path):
    sam = tmp_path / "a.sam"
    sam.write_text(SAM)
    for name in ("S0", "S1"):
        assert main(["depth", "sample", "--sam", str(sam), "--name", name, "--separator", "C",
                     "--halves", "--out-prefix", str(tmp_path / "out" / name)]) == 0  # fmt: skip
    halves = tmp_path / "out" / "S0.halves.tsv.gz"
    with gzip.open(halves, "rt") as fh:
        lines = fh.read().splitlines()
    assert lines[0] == "contig_id\tS0_h1\tS0_h2"
    assert lines[3] == "S1C0\t0.800000\t0.200000"
    table = tmp_path / "split.tsv.gz"
    assert main(["depth", "merge", "--halves", "--out", str(table), str(halves),
                 str(tmp_path / "out" / "S1.halves.tsv.gz")]) == 0  # fmt: skip
    from binner.encoder import read_split_depth

    h1, h2, names = read_split_depth(table, ["S1C1", "S0C0"])
    assert names == ["S0", "S1"]
    np.testing.assert_allclose(h1, [[1.16, 1.16], [0.8, 0.8]])
    np.testing.assert_allclose(h2, [[0.6, 0.6], [0.0, 0.0]])
    with pytest.raises(ValueError, match="not a sample halves file"):
        merge_halves([tmp_path / "out" / "S0.depth.tsv.gz"], tmp_path / "x.tsv")
    with pytest.raises(ValueError, match="duplicate"):
        merge_halves([halves, halves], tmp_path / "x.tsv")
