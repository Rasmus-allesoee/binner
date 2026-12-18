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
from binner.pooled import join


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


# --- tolerant linking (E066) --------------------------------------------------------------


def noisy_samples(rng, genomes, samples, subs, coverage=(2, 5), fragment=270):
    """Contigs as arrays: read-covered stretches (two fragments deep) of each genome per sample,
    each copy with its own substitutions, on either strand. `genomes[k]` lists the samples
    genome k is in (all if None). Returns Contigs and each contig's genome."""
    seqs, sample, label = [], [], []
    for s in range(samples):
        for k, (g, where) in enumerate(genomes):
            if where is not None and s not in where:
                continue
            start = rng.integers(0, len(g) - fragment, int(rng.uniform(*coverage) * len(g) / 270))
            depth = np.zeros(len(g) + 1, dtype=np.int64)
            np.add.at(depth, start, 1)
            np.add.at(depth, start + fragment, -1)
            ok = np.concatenate([[False], np.cumsum(depth)[:-1] >= 2, [False]])
            for a, b in zip(np.flatnonzero(~ok[:-1] & ok[1:]), np.flatnonzero(ok[:-1] & ~ok[1:]),
                            strict=True):  # fmt: skip
                if b - a < 200:
                    continue
                x = g[a:b].copy()
                w = np.flatnonzero(rng.random(len(x)) < subs)
                x[w] = (x[w] + rng.integers(1, 4, len(w))) % 4
                seqs.append((3 - x)[::-1] if rng.random() < 0.5 else x)
                sample.append(s)
                label.append(k)
    start = np.concatenate([[0], np.cumsum([len(x) for x in seqs])]).astype(np.int64)
    names = [f"S{s}C{i}" for i, s in enumerate(sample)]
    c = L.Contigs(names, np.array(sample, np.int32), start, np.concatenate(seqs).astype(np.uint8))
    return c, np.array(label)


def bp_n50(pieces, contigs):
    span = pieces.span[pieces.piece].astype(float)
    order = np.argsort(-span)
    cum = np.cumsum(contigs.length[order].astype(float))
    return span[order][np.searchsorted(cum, cum[-1] / 2)]


def mixed(pieces, label):
    many = np.flatnonzero(np.bincount(pieces.piece) > 1)
    return sum(len(set(label[pieces.piece == k].tolist())) > 1 for k in many), len(many)


@pytest.fixture(scope="module")
def genome_200k():
    return np.random.default_rng(7).integers(0, 4, 200_000).astype(np.uint8)


def test_tolerant_linking_without_tolerance_is_exact_linking(genome_200k):
    c, _ = noisy_samples(np.random.default_rng(1), [(genome_200k, None)], 8, 0.0)
    exact, tol = L.link(c), L.link(c, eps=1e-9, hang=0)
    assert exact.stats["links"] > 100 and tol.stats["links"] == exact.stats["links"]
    pairs = set(zip(exact.piece.tolist(), tol.piece.tolist(), strict=True))
    assert len(pairs) == len(exact.span) == len(tol.span)
    assert np.array_equal(exact.span, tol.span) and tol.stats["layout_conflicts"] == 0
    with pytest.raises(ValueError, match="eps"):
        L.link(c, eps=1.0)


def test_tolerant_linking_joins_contigs_that_carry_errors(genome_200k):
    c, _ = noisy_samples(np.random.default_rng(2), [(genome_200k, None)], 8, 1e-3)
    exact, tol = L.link(c), L.link(c, eps=0.01)
    contigs = L.Pieces(np.arange(len(c.names)), np.zeros(len(c.names), int),
                       np.zeros(len(c.names), bool), c.length.copy())  # fmt: skip
    assert bp_n50(exact, c) < 2 * bp_n50(contigs, c)  # one error per kb hides most overlaps
    assert bp_n50(tol, c) > 10 * bp_n50(exact, c)
    assert tol.stats["overlaps_with_edits"] > tol.stats["overlaps"] / 4
    text = L.sequences(c, tol, np.arange(3))  # laid out within a few bases
    assert [len(t) for t in text] == tol.span[:3].tolist()


def test_tolerant_linking_keeps_strains_of_different_samples_apart(genome_200k):
    rng = np.random.default_rng(3)
    other = genome_200k.copy()
    w = np.flatnonzero(rng.random(len(other)) < 0.03)
    other[w] = (other[w] + rng.integers(1, 4, len(w))) % 4
    c, label = noisy_samples(rng, [(genome_200k, range(4)), (other, range(4, 8))], 8, 1e-3)
    bad, many = mixed(L.link(c, eps=0.01), label)
    assert many > 50 and bad == 0


def test_calibration_is_zero_on_error_free_contigs_and_follows_their_errors(genome_200k):
    clean, _ = noisy_samples(np.random.default_rng(4), [(genome_200k, None)], 8, 0.0)
    eps, record = L.tolerance(clean, 8)
    assert record["containments"] > 50 and record["q10"] == 0 and eps == 0
    assert record["zero_share"] > 0.9
    noisy, _ = noisy_samples(np.random.default_rng(4), [(genome_200k, None)], 8, 5e-3)
    eps, record = L.tolerance(noisy, 8)
    # two copies with 0.5% errors each differ at about 1%
    assert 0.004 < record["median"] < 0.02 and eps == pytest.approx(8 * record["q10"])
    assert L.calibrate(noisy, queries=50) != L.calibrate(noisy)  # a sample of the contigs
    assert L.calibrate(noisy) == L.calibrate(noisy, threads=1)  # and a fixed one
    assert L.tolerance(noisy, 0) == (0.0, {})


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
    on = run(*args, Config(**POOLED, pooled="joint"), tmp_path / "on", **kw)
    assert share(off.binning, c, "gA") > 0.99 and share(off.binning, c, "gD") < 0.2
    assert share(on.binning, c, "gD") > 0.9 and share(on.binning, c, "gA") > 0.99
    for b in set(on.binning.values()):  # no bin mixes the two genomes
        assert len({c["origin"][x] for x, y in on.binning.items() if y == b}) == 1
    stats = on.stats["pooled"]
    assert stats["versions_new"] >= 4 and stats["link"]["pieces"] < stats["link"]["contigs"]
    assert on.stats["contigs_binned"] == len(on.binning)
    assert on.stats["bp_binned"] == sum(c["lengths"][x] for x in on.binning)
    rows = [r.split("\t") for r in (tmp_path / "on" / "pooled.tsv").read_text().splitlines()]
    assert rows[0] == ["bin_id", "sample", "contigs", "bp", "replaces"]
    assert len(rows) - 1 == stats["versions_new"] + stats["versions_replacing"]
    in_pooled = sum(b.startswith("pooled_") for b in on.binning.values())
    assert sum(int(r[2]) for r in rows[1:]) == in_pooled
    selected = (tmp_path / "on" / "pooled-selection.tsv").read_text().splitlines()
    assert len(selected) == stats["bins"] + 1
    assert not (tmp_path / "off" / "pooled.tsv").exists()
    # error-free contigs: the calibrated tolerance is 0, so the pass links exactly as D045
    tol = run(*args, Config(**POOLED, pooled="joint", pooled_tolerance=8), tmp_path / "tol", **kw)
    assert tol.binning == on.binning
    calibration = tol.stats["pooled"]["calibration"]
    assert calibration["containments"] > 0 and calibration["q10"] == 0 == calibration["eps"]
    assert "calibration" not in stats and "eps" not in tol.stats["pooled"]["link"]


def test_taxonomy_mode_runs_in_the_pooled_pass(shallow_community, monkeypatch, tmp_path):
    # E069: the pass's pieces take their contigs' labels; before, this config failed.
    from types import MappingProxyType

    from binner import markers
    from binner.taxonomy import write_taxa

    c = shallow_community
    monkeypatch.setattr(markers, "PANELS", MappingProxyType({"test-panel": c["panel"]}))
    taxa = tmp_path / "taxa.tsv"
    write_taxa(taxa, {name: {"genus": "G", "species": g} for name, g in c["origin"].items()})
    args = (c["root"] / "contigs.fna", c["root"] / "depth.tsv")
    config = Config(**POOLED, pooled="joint", taxonomy_candidates=True,
                    taxonomy_ranks=("species", "genus"))  # fmt: skip
    got = run(*args, config, tmp_path / "taxa", refs_dir=c["root"], separator="C",
              taxonomy_path=taxa)  # fmt: skip
    assert share(got.binning, c, "gD") > 0.9 and share(got.binning, c, "gA") > 0.99
    inner = got.stats["pooled"]["pass"]["taxonomy"]
    assert inner["species"]["taxa"] == 2 and inner["genus"]["taxa"] == 1
    assert got.stats["taxonomy"]["species"]["candidates"] >= 1


def test_pooled_is_a_config_key_that_keeps_old_digests():
    base = Config(**POOLED)
    assert base.pooled == "off"
    assert Config(**POOLED, pooled_min_overlap=31).digest() == base.digest()
    assert Config(**POOLED, pooled="joint").digest() != base.digest()
    assert Config(**POOLED, pooled_tolerance=0).digest() == base.digest()
    assert Config(**POOLED, pooled_tolerance=8).digest() != base.digest()
    for bad in (dict(pooled="yes"), dict(pooled_min_overlap=20), dict(pooled_single_min_bp=-1),
                dict(pooled_tolerance=-1), dict(pooled_tolerance=51)):  # fmt: skip
        with pytest.raises(ValueError, match="pooled"):
            Config(**POOLED, **bad)
    with pytest.raises(ValueError, match="multisplit"):
        Config(**{**POOLED, "multisplit": "off"}, pooled="joint")


# --- which version a sample keeps --------------------------------------------------------------


def joined(own, pooled, own_quality, pooled_quality, samples=None, bp=100, min_bin_bp=150):
    n = len(own)
    return join(np.array(own), np.array(pooled), np.zeros(n, int) if samples is None else
                np.array(samples), np.full(n, bp), np.array(own_quality, float),
                np.array(pooled_quality, float), min_bin_bp)  # fmt: skip


def test_join_adds_what_the_sample_missed():
    # Pooled bin 0 holds unbinned contigs of two samples; sample 1 has one contig of it only.
    own, taken, added = joined([0, 0, -1, -1, -1], [-1, -1, 0, 0, 0], [90], [10],
                               samples=[0, 0, 0, 0, 1])  # fmt: skip
    assert own.tolist() == [0, 0, -1, -1, -1] and taken.tolist() == [-1, -1, 0, 0, -1]
    assert [(a.pooled, a.sample, a.contigs, a.bp, a.replaced) for a in added] == [
        (0, 0, 2, 200, ())
    ]


def test_join_replaces_only_by_a_better_version_at_least_as_large():
    own, pooled = [0, 0, 0, -1], [0, 0, 0, 0]
    _, taken, added = joined(own, pooled, [80], [80])
    assert taken.tolist() == [0, 0, 0, 0] and added[0].replaced == (0,)
    kept, taken, added = joined(own, pooled, [81], [80])  # lower marker quality
    assert kept.tolist() == own and (taken == -1).all() and not added
    kept, taken, _ = joined([0, 0, 0, 0], [0, 0, 0, -1], [80], [99])  # smaller
    assert kept.tolist() == [0, 0, 0, 0] and (taken == -1).all()


def test_join_drops_a_replaced_bins_leftovers_and_spares_other_bins():
    # The version holds bin 0 but for one contig, and a sliver (1 of 20 contigs) of bin 1.
    own = [0] * 10 + [1] * 20
    pooled = [0] * 9 + [-1] + [0] + [-1] * 19
    kept, taken, added = joined(own, pooled, [50, 99], [60])
    assert taken[:9].tolist() == [0] * 9 and added[0].replaced == (0,)
    assert kept[9] == -1 and taken[9] == -1  # the leftover is unbinned
    assert (kept[10:] == 1).all() and (taken[10:] == -1).all()  # bin 1 is whole
    assert not ((kept >= 0) & (taken >= 0)).any()


def test_join_takes_the_best_pooled_bin_first():
    # Both pooled bins overlap bin 0. The better one replaces it; the other then finds its
    # own contigs free and becomes a new bin.
    kept, taken, added = joined([0] * 6, [0, 0, 1, 1, 1, 1], [10], [20, 30], min_bin_bp=150)
    assert (kept == 0).sum() == 6 and not added  # neither is as large as bin 0
    kept, taken, added = joined([0, 0, 0, 0, 0, -1, -1], [0, 0, 1, 1, 1, 1, 1], [10], [20, 30])
    assert [a.pooled for a in added] == [1, 0]
    assert taken.tolist() == [0, 0, 1, 1, 1, 1, 1] and added[1].replaced == ()
