"""Label recruitment for the taxonomy mode (E076, `binner.taxrecruit`, `taxonomy_recruit`)."""

from __future__ import annotations

import shutil

import numpy as np
import pytest
from scipy import sparse

from binner.pipeline import Config, run
from binner.taxonomy import write_taxa
from binner.taxrecruit import label_candidates, own_sample_depth, recruit_by_label, self_redundant

HAS_MINIMAP2 = shutil.which("minimap2") is not None
A, B, MID = np.array([1.0, 0.0]), np.array([0.0, 1.0]), np.array([0.8, 0.6])


def community():
    """Sample 0: bin A (10 x 20 kb at a), bin B (10 at b, 2 at mid), six unbinned contigs
    near a or mid, and 20 unlabelled unbinned contigs at mid. Sample 1: a 40 kb bin at a
    (too small to receive) and one candidate."""
    rng = np.random.default_rng(1)
    rows = []  # (id, sample, length, direction, species, depth, family or -1, bin or None)
    for k in range(10):
        depth = 2.3 + (k - 4.5) * 0.0066
        rows.append((f"S0Ca{k}", 0, 20_000, A, 0, depth, 0 if k == 0 else -1, "A"))
    for k in range(10):
        rows.append((f"S0Cb{k}", 0, 20_000, B, 1, 3.0, -1, "B"))
    for k in range(2):
        rows.append((f"S0Cm{k}", 0, 20_000, MID, 1, 3.0, -1, "B"))
    rows += [
        ("S0Cgood", 0, 2000, A, 0, 2.31, 1, None),
        ("S0Cwrong", 0, 2000, A, 1, 2.31, -1, None),
        ("S0Cdup", 0, 2000, A, 0, 2.31, 0, None),
        ("S0Cdeep", 0, 2000, A, 0, 5.0, -1, None),
        ("S0Cnolabel", 0, 2000, A, -1, 2.31, -1, None),
        ("S0Cneigh", 0, 2000, MID, 0, 2.31, -1, None),
    ]
    for k in range(20):
        rows.append((f"S0Ccloud{k}", 0, 1500, MID, -1, 2.31, -1, None))
    for k in range(2):
        rows.append((f"S1Cc{k}", 1, 20_000, A, 0, 2.3, -1, "C"))
    rows.append(("S1Clone", 1, 2000, A, 0, 2.3, -1, None))
    ids = [r[0] for r in rows]
    samples = np.array([r[1] for r in rows], dtype=np.int32)
    lengths = np.array([r[2] for r in rows], dtype=np.int64)
    x = np.array([np.concatenate([r[3], r[3]]) for r in rows]) + rng.normal(0, 1e-3, (len(rows), 4))
    species = np.array([r[4] for r in rows], dtype=np.int64)
    own = np.array([r[5] for r in rows])
    fam = [(i, r[6]) for i, r in enumerate(rows) if r[6] >= 0]
    counts = sparse.csr_matrix(
        (np.ones(len(fam)), ([a for a, _ in fam], [f for _, f in fam])), shape=(len(rows), 2)
    )
    binning = {r[0]: r[7] for r in rows if r[7] is not None}
    return ids, samples, lengths, x, species, own, counts, binning


def test_label_candidates_apply_label_marker_depth_and_neighbourhood_tests():
    ids, samples, lengths, x, species, own, counts, binning = community()
    args = (binning, ids, lengths, samples, x, 2, species, counts, own)
    i, p, pieces, stats = label_candidates(*args)
    # Only the contig that passes all four tests remains; it goes to bin A in its own sample.
    assert [ids[a] for a in i] == ["S0Cgood"] and pieces[p[0]] == ("A", 0)
    # Pieces of at least 100 kb only: A and B in sample 0 (C holds 40 kb).
    assert sorted(pieces) == [("A", 0), ("B", 0)]
    # wrong fails the label, dup the markers, deep the depth, neigh the neighbourhood.
    # Labelled and unbinned in a sample with a target: good, wrong, dup, deep and neigh (S1Clone
    # has no bin of 100 kb in its sample, S0Cnolabel no label).
    assert stats["labelled_unbinned"] == 5
    passed = [stats[k] for k in ("label", "markers", "depth", "neighbourhood")]
    assert passed == [4, 3, 2, 1]


def test_own_sample_depth_reads_each_contigs_own_column():
    values = np.array([[3.0, 7.0, 1.0], [5.0, 0.0, 2.0]])
    got = own_sample_depth(["S2", "S1", "S2_asm_em"], values, np.array([1, 0]), ("S2", "S1"))
    assert np.allclose(got, np.log1p([7.0, 5.0]))
    with pytest.raises(ValueError, match="no column"):
        own_sample_depth(["S1"], values[:, :1], np.array([0, 0]), ("S9",))


def _seq(rng, n):
    return "".join(rng.choice(list("ACGT"), n))


def _mutate(rng, s, rate):
    s = list(s)
    for k in np.flatnonzero(rng.random(len(s)) < rate):
        s[k] = "ACGT"[("ACGT".index(s[k]) + 1) % 4]
    return "".join(s)


@pytest.mark.skipif(not HAS_MINIMAP2, reason="minimap2 is not on PATH")
def test_self_redundant_flags_a_copy_of_the_bins_own_contigs(tmp_path):
    rng = np.random.default_rng(2)
    t1, t2, t3 = _seq(rng, 8000), _seq(rng, 8000), _seq(rng, 8000)
    seqs = {"S0Ct1": t1, "S0Ct2": t2, "S0Ct3": t3,
            "S0Ccopy": _mutate(rng, t1[1000:4000], 0.01),  # another strain's copy of A's region
            "S0Crand": _seq(rng, 3000),
            "S0Cother": t3[0:3000]}  # fmt: skip # a copy of B's contig, tried against A
    path = tmp_path / "c.fna"
    path.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    ids = list(seqs)
    binning = {"S0Ct1": "A", "S0Ct2": "A", "S0Ct3": "B"}
    got = self_redundant(np.array([3, 4, 5]), np.array([0, 0, 0]), [("A", 0), ("B", 0)], ids,
                         binning, np.zeros(len(ids), dtype=np.int32), path)  # fmt: skip
    assert got.tolist() == [True, False, False]


@pytest.mark.skipif(not HAS_MINIMAP2, reason="minimap2 is not on PATH")
def test_recruit_by_label_adds_the_contig_unless_it_copies_the_bin(tmp_path):
    ids, samples, lengths, x, species, own, counts, binning = community()
    rng = np.random.default_rng(3)
    seqs = {c: _seq(rng, int(n)) for c, n in zip(ids, lengths, strict=True)}
    path = tmp_path / "c.fna"
    path.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    args = (ids, lengths, samples, x, 2, species, counts, own)
    new, stats, added = recruit_by_label(binning, *args, path)
    assert added == [("S0Cgood", "A")] and new == {**binning, "S0Cgood": "A"}
    assert stats["added"] == 1 and stats["bp_added"] == 2000
    seqs["S0Cgood"] = _mutate(rng, seqs["S0Ca3"][5000:7000], 0.01)
    path.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    new, stats, added = recruit_by_label(binning, *args, path)
    assert added == [] and new == binning and stats["neighbourhood"] == 1


def test_taxonomy_recruit_key_is_off_by_default_and_checked():
    default = Config.from_yaml("configs/default.yaml")
    assert default.taxonomy_recruit is False and not default.uses_taxonomy()
    on = Config(**{**default.__dict__, "taxonomy_recruit": True})
    assert on.uses_taxonomy() and on.digest() != default.digest()
    with pytest.raises(ValueError, match="taxonomy_recruit needs"):
        Config(**{**default.__dict__, "taxonomy_recruit": True, "features": "v0"})
    with pytest.raises(ValueError, match="taxonomy_recruit needs"):
        Config(**{**default.__dict__, "taxonomy_recruit": True, "multisplit": "off",
                  "pooled": "off"})  # fmt: skip
    with pytest.raises(ValueError, match="true or false"):
        Config(**{**default.__dict__, "taxonomy_recruit": "yes"})


@pytest.mark.skipif(not HAS_MINIMAP2, reason="minimap2 is not on PATH")
def test_v0_runs_the_label_recruiter_after_the_split(multisplit_community, multisplit_panel,
                                                       tmp_path):  # fmt: skip
    # The stage runs on a multi-split input with the pooled pass (whose own run turns it off),
    # and only ever adds contigs whose genome is their bin's majority genome.
    import csv

    from binner.io import read_depth, read_fasta
    from binner.pipeline import v0_features

    com = multisplit_community
    base = dict(method="v0", min_contig_length=1000, markers="test-panel", knn_k=10,
                leiden_percentiles=(100,), leiden_bandwidths=(0.5, 1.0),
                leiden_resolutions=(0.05, 1.0), singleton_min_bp=5500, min_bin_bp=0,
                multisplit="split-and-cluster", pooled="joint")  # fmt: skip
    ids, seqs = [], []
    for name, seq in read_fasta(com["contigs"]):
        if len(seq) >= 1000:
            ids.append(name)
            seqs.append(seq)
    feats = tmp_path / "f.npz"
    np.savez(feats, ids=np.array(ids), x=v0_features(seqs, read_depth(com["depth"]).rows(ids),
                                                      Config(**base)))  # fmt: skip
    with open(com["truth"]) as fh:
        genome = {r["contig_id"]: r["genome_id"] for r in csv.DictReader(fh, delimiter="\t")}
    taxa = tmp_path / "taxa.tsv"
    write_taxa(taxa, {c: {"species": g} for c, g in genome.items() if g})
    config = Config(**base, features="file", taxonomy_split="species", taxonomy_recruit=True)
    result = run(com["contigs"], com["depth"], config, tmp_path / "out", refs_dir=com["root"],
                 separator="C", features_path=feats, taxonomy_path=taxa)  # fmt: skip
    st = result.stats["taxonomy_recruit"]
    assert st["added"] >= 0 and "seconds_align" in st
    for b in set(result.binning.values()):
        members = [genome.get(c) for c, x in result.binning.items() if x == b]
        assert len(set(members) - {None}) == 1
    if st["added"]:
        assert (tmp_path / "out" / "taxonomy-recruits.tsv").exists()


def test_recruits_outside_the_pooled_pass_count_in_bp_binned(multisplit_community,
                                                              multisplit_panel, tmp_path,
                                                              monkeypatch):  # fmt: skip
    # E076's first VM run crashed here: the pooled pass's length map holds only the contigs
    # it joined, so a recruit it never touched had no length. Force one such recruit.
    import binner.taxrecruit as tr
    from binner.io import read_depth, read_fasta
    from binner.pipeline import v0_features

    com = multisplit_community
    base = dict(method="v0", min_contig_length=1000, markers="test-panel", knn_k=10,
                leiden_percentiles=(100,), leiden_bandwidths=(0.5, 1.0),
                leiden_resolutions=(0.05, 1.0), singleton_min_bp=5500, min_bin_bp=0,
                multisplit="split-and-cluster", pooled="joint")  # fmt: skip
    length = {name: len(seq) for name, seq in read_fasta(com["contigs"]) if len(seq) >= 1000}
    ids = list(length)
    seqs = [s for n, s in read_fasta(com["contigs"]) if n in length]
    feats = tmp_path / "f.npz"
    np.savez(feats, ids=np.array(ids), x=v0_features(seqs, read_depth(com["depth"]).rows(ids),
                                                      Config(**base)))  # fmt: skip
    taxa = tmp_path / "taxa.tsv"
    write_taxa(taxa, {c: {"species": "s"} for c in ids})
    forced = []

    def fake(binning, ids, *args, **kwargs):
        free = [c for c in ids if c not in binning]
        assert free and binning
        forced.append(free[0])
        new = dict(binning)
        new[free[0]] = next(iter(binning.values()))
        return new, {"added": 1}, [(free[0], new[free[0]])]

    import binner.pipeline as pl

    real_pooled = pl._pooled

    def pooled(*args, **kwargs):  # leave one contig out of the pooled pass, as on real data
        joined, used, stats, arts = real_pooled(*args, **kwargs)
        gone = sorted(used)[0]
        joined.pop(gone, None)
        used.pop(gone)
        return joined, used, stats, arts

    monkeypatch.setattr(pl, "_pooled", pooled)
    monkeypatch.setattr(tr, "recruit_by_label", fake)
    config = Config(**base, features="file", taxonomy_split="species", taxonomy_recruit=True)
    result = run(com["contigs"], com["depth"], config, tmp_path / "out", refs_dir=com["root"],
                 separator="C", features_path=feats, taxonomy_path=taxa)  # fmt: skip
    assert forced and forced[0] in result.binning
    assert result.stats["bp_binned"] == sum(length[c] for c in result.binning)
