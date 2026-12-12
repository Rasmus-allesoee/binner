"""Cross-sample linking (E065) and v0's pooled pass.

`binner.link` is checked against brute force on small simulated assemblies, then v0 on
samples that each hold only fragments of a genome, which no single sample can bin.
"""

from __future__ import annotations

import gzip

import numpy as np
import pytest
from synthetic_genes import flank, gene, protein, revcomp, write_panel

from binner import link as L
from binner.pipeline import Config, run


def rng_genome(rng, n):
    return "".join(rng.choice(list("ACGT"), n))


def shallow(rng, seq, coverage, fragment=270):
    """The covered intervals of a genome at this fragment coverage, as a gold standard cuts it."""
    start = np.sort(rng.integers(0, len(seq) - fragment, int(coverage * len(seq) / fragment)))
    spans, lo, hi = [], int(start[0]), int(start[0]) + fragment
    for x in start[1:].tolist():
        if x < hi:
            hi = max(hi, x + fragment)
        else:
            spans.append((lo, hi))
            lo, hi = x, x + fragment
    return [*spans, (lo, hi)]


def write_fasta(path, records, width=60):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as fh:
        for name, seq in records:
            fh.write(f">{name} a comment\n")
            fh.writelines(seq[i : i + width] + "\n" for i in range(0, len(seq), width))
    return path


@pytest.fixture(scope="module")
def assemblies(tmp_path_factory):
    """Five shallow samples of an unrelated pair and of two strains (a SNP per ~200 bp)."""
    rng = np.random.default_rng(3)
    one, strain = rng_genome(rng, 12_000), rng_genome(rng, 9_000)
    other = list(strain)
    for i in np.flatnonzero(rng.random(len(other)) < 1 / 200):
        other[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[other[i]]
    genomes = {"one": one, "x": strain, "y": "".join(other)}
    records, origin = [], {}
    for s in range(5):
        for g, seq in genomes.items():
            for lo, hi in shallow(rng, seq, 1.5):
                name = f"S{s}C{len(records)}"
                piece = seq[lo:hi]
                records.append((name, revcomp(piece) if rng.random() < 0.5 else piece))
                origin[name] = g
    path = write_fasta(tmp_path_factory.mktemp("link") / "contigs.fna.gz", records)
    return {"path": path, "records": records, "origin": origin, "genomes": genomes}


def test_read_contigs(assemblies, tmp_path):
    c = L.read_contigs(assemblies["path"], "C")
    assert c.names == [n for n, _ in assemblies["records"]]
    assert c.sample.tolist() == [int(n[1]) for n in c.names]
    assert c.length.tolist() == [len(s) for _, s in assemblies["records"]]
    i = len(c.names) // 2
    codes = c.seq[c.start[i] : c.start[i + 1]]
    assert "".join("ACGTN"[b] for b in codes) == assemblies["records"][i][1]
    plain = write_fasta(tmp_path / "x.fna", [("S1C0", "acgtnRA"), ("S2C0", "TT")])
    c = L.read_contigs(plain, "C")
    assert c.seq.tolist() == [0, 1, 2, 3, 4, 4, 0, 3, 3] and c.start.tolist() == [0, 7, 9]
    with pytest.raises(ValueError, match="separator"):
        L.read_contigs(plain, "|")


def test_overlaps_match_brute_force(assemblies):
    records = assemblies["records"][:90]  # two samples and part of a third
    seqs = [s for _, s in records]
    start = np.concatenate([[0], np.cumsum([len(s) for s in seqs])]).astype(np.int64)
    c = L.Contigs([n for n, _ in records], np.array([int(n[1]) for n, _ in records], np.int32),
                  start, L._CODE[np.frombuffer("".join(seqs).encode(), np.uint8)])  # fmt: skip
    key, forward, valid = L._end_kmers(c.seq, c.start)
    entry = np.flatnonzero(valid)
    entry = entry[np.argsort(key[entry], kind="stable")]
    words = L._build_filter(key[entry], 14)
    pairs = L._overlaps(c.seq, c.start, key[entry], entry, forward, words, 14, 31)
    got = {tuple(int(v) for v in row) for row in pairs}
    assert len(got) == len(pairs)  # each overlap once
    want = set()
    for q in range(len(seqs)):
        for t in range(len(seqs)):
            if q == t:
                continue
            lq, lt = len(seqs[q]), len(seqs[t])
            for rc in (0, 1):
                b = revcomp(seqs[t]) if rc else seqs[t]
                for off in range(31 - lt, lq - 30):
                    lo, hi = max(off, 0), min(off + lt, lq)
                    if hi - lo < 31 or seqs[q][lo:hi] != b[lo - off : hi - off]:
                        continue
                    inside, holds = off >= 0 and off + lt <= lq, off <= 0 and off + lt >= lq
                    if (inside and not holds) or (inside == holds and q < t):
                        want.add((q, t, off, rc))
    assert got == want and want


def test_pieces_are_exact_and_strains_stay_apart(assemblies):
    c = L.read_contigs(assemblies["path"], "C")
    p = L.link(c)
    assert p.stats["layout_conflicts"] == 0 and (np.diff(p.span) <= 0).all()
    text = L.sequences(c, p, np.arange(len(p.span)))
    assert [len(t) for t in text] == p.span.tolist()
    genomes = assemblies["genomes"]
    members: dict[int, set] = {}
    for i, name in enumerate(c.names):
        members.setdefault(int(p.piece[i]), set()).add(assemblies["origin"][name])
        seq = assemblies["records"][i][1]
        at = int(p.offset[i])
        laid = text[p.piece[i]][at : at + len(seq)]
        assert laid == (revcomp(seq) if p.reverse[i] else seq)
    for k, names in members.items():
        assert names <= {"x", "y"} or names == {"one"}  # nothing joins the unrelated genome
        if len(names) == 1:
            seq = genomes[next(iter(names))]
            assert text[k] in seq or revcomp(text[k]) in seq
    # five samples at 1.5x: none holds the genome, together they do in few pieces
    longest = max(len(s) for n, s in assemblies["records"] if assemblies["origin"][n] == "one")
    assert longest < 3_000 < 10_000 < p.span[0]
    mixed = sum(len(n) > 1 for n in members.values())
    assert mixed <= 0.05 * len(members)
    assert L.link(c, threads=1).piece.tolist() == p.piece.tolist()


def test_piece_depth_adds_up_over_a_locus():
    seq = L._CODE[np.frombuffer(b"A" * 100, np.uint8)]
    c = L.Contigs(["S1C0", "S2C0", "S1C1"], np.array([0, 1, 0]), np.array([0, 40, 80, 100]), seq)
    p = L.Pieces(np.array([0, 0, 1]), np.array([0, 20, 0]), np.zeros(3, bool), np.array([60, 20]))
    rows = np.array([[3.0, 5.0], [1.5, 7.0], [2.0, 2.0]])
    got = L.depth(c, p, rows, plain=[0])
    assert got[0].tolist() == [(40 * 3 + 40 * 1.5) / 60, 6.0]  # bases over the span; a mean
    assert got[1].tolist() == [2.0, 2.0]
    with pytest.raises(ValueError, match="min_overlap"):
        L.link(c, 20)


# --- v0's pooled pass ---------------------------------------------------------------------


POOLED = dict(
    method="v0",
    min_contig_length=1000,
    markers="test-panel",
    knn_k=10,
    leiden_percentiles=(100,),
    leiden_bandwidths=(0.5, 1.0),
    leiden_resolutions=(0.05, 1.0),
    singleton_min_bp=10**9,
    min_bin_bp=0,
    multisplit="split-and-cluster",
)


@pytest.fixture(scope="module")
def shallow_community(tmp_path_factory):
    """Genome gD is in five samples at 1.6 fragments' coverage each; gA is whole in S0."""
    root = tmp_path_factory.mktemp("pooled")
    rng = np.random.default_rng(17)
    proteins = {f"FAM{i}": protein(rng, 160) for i in range(8)}
    panel = write_panel(root / "panel.hmm", proteins, name="test-panel")

    def genome(gc):
        prob = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
        parts = []
        for prot in proteins.values():
            parts += ["".join(rng.choice(list("ACGT"), 3500, p=prob)), flank(rng, 120),
                      gene(rng, prot), flank(rng, 120)]  # fmt: skip
        return "".join(parts)

    whole, thin = genome(0.35), genome(0.62)
    records, rows, origin = [], [], {}
    for i in range(0, len(whole) - 2000, 2200):
        records.append((f"S0C{len(records)}", whole[i : i + 2200]))
        rows.append([20.0, 0, 0, 0, 0])
        origin[records[-1][0]] = "gA"
    for s in range(5):
        for lo, hi in shallow(rng, thin, 1.6):
            records.append((f"S{s}C{len(records)}", thin[lo:hi]))
            rows.append([1.8 if k == s else 0.0 for k in range(5)])  # its own sample's reads
            origin[records[-1][0]] = "gD"
    write_fasta(root / "contigs.fna", records)
    with open(root / "depth.tsv", "w") as fh:
        fh.write("contig_id\t" + "\t".join(f"S{s}" for s in range(5)) + "\n")
        for (name, _), row in zip(records, rows, strict=True):
            fh.write(name + "\t" + "\t".join(f"{x:.3f}" for x in row) + "\n")
    return {"root": root, "panel": panel, "origin": origin, "lengths": dict(
        (n, len(s)) for n, s in records)}  # fmt: skip


def share(binning, community, genome):
    """The bp share of a genome that its best bin holds, over all samples."""
    bp: dict[str, int] = {}
    total = 0
    for name, g in community["origin"].items():
        if g == genome:
            total += community["lengths"][name]
            if name in binning:
                bp[binning[name]] = bp.get(binning[name], 0) + community["lengths"][name]
    return max(bp.values(), default=0) / total


def test_pooled_pass_bins_a_genome_no_sample_holds(shallow_community, monkeypatch, tmp_path):
    from types import MappingProxyType

    from binner import markers

    c = shallow_community
    monkeypatch.setattr(markers, "PANELS", MappingProxyType({"test-panel": c["panel"]}))
    args = (c["root"] / "contigs.fna", c["root"] / "depth.tsv")
    kw = dict(refs_dir=c["root"], separator="C")
    off = run(*args, Config(**POOLED), tmp_path / "off", **kw)
    on = run(*args, Config(**POOLED, pooled="residual"), tmp_path / "on", **kw)
    assert share(off.binning, c, "gA") > 0.99 and share(off.binning, c, "gD") < 0.2
    assert share(on.binning, c, "gD") > 0.9
    # the per-sample bins stay as they are, and no contig changes bin
    assert off.binning.items() <= on.binning.items()
    added = set(on.binning) - set(off.binning)
    assert {c["origin"][x] for x in added} == {"gD"}
    assert {on.binning[x] for x in added} == {"pooled_00001"}
    stats = on.stats["pooled"]
    assert stats["bins"] == 1 and stats["contigs_added"] == len(added)
    assert on.stats["contigs_binned"] == len(on.binning)
    lines = (tmp_path / "on" / "pooled.tsv").read_text().splitlines()
    assert lines[0] == "contig_id\tbin_id\tpiece" and len(lines) == len(added) + 1
    assert len((tmp_path / "on" / "pooled-selection.tsv").read_text().splitlines()) == 2
    assert not (tmp_path / "off" / "pooled.tsv").exists()


def test_pooled_is_a_config_key_that_keeps_old_digests():
    base = Config(**POOLED)
    assert base.pooled == "off"
    assert Config(**POOLED, pooled_min_overlap=31).digest() == base.digest()
    assert Config(**POOLED, pooled="residual").digest() != base.digest()
    for bad in (dict(pooled="yes"), dict(pooled_min_overlap=20), dict(pooled_max_binned=0)):
        with pytest.raises(ValueError, match="pooled"):
            Config(**POOLED, **bad)
    with pytest.raises(ValueError, match="multisplit"):
        Config(**{**POOLED, "multisplit": "off"}, pooled="residual")
