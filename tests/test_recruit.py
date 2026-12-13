"""Recruitment after selection (binner.recruit, E062): fusion, likelihood recruitment and
its calibrated rejection, on a synthetic community; and its wiring into v0's config and
pipeline."""

from __future__ import annotations

import json

import numpy as np
import pytest
from scipy import sparse

from binner.pipeline import Config, run
from binner.recruit import RecruitParams, band_of, recruit

# genome: (GC fraction, depth per sample in reads-per-bp units)
GENOMES = {"A": (0.36, (8.0, 2.0)), "B": (0.52, (2.0, 9.0)), "C": (0.62, (5.0, 5.0))}


def _seq(rng, length: int, gc: float) -> str:
    return "".join(
        rng.choice(list("ACGT"), size=length, p=[(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2])
    )


def _depth(rng, means, length: int) -> np.ndarray:
    """Plain and asm-em columns (the `sam` layout) from Poisson reads of 150 bp."""
    reads = rng.poisson(np.array(means) * length / 150.0)
    plain = reads * 150.0 / length
    return np.concatenate([plain, plain])


def community(seed: int = 3, n_long: int = 300, n_short: int = 60, split_a: int = 0) -> dict:
    """Long contigs (eligible) of A, B and C, then short ones (500-999 bp) of each.

    Bins: A's and B's long contigs (A's last `split_a` long contigs left out). Pool: C's
    long contigs as one candidate, and A's left-out ones as another.
    """
    rng = np.random.default_rng(seed)
    seqs, lengths, depth, genome = [], [], [], []
    for g, (gc, means) in GENOMES.items():
        for _ in range(n_long):
            n = int(rng.integers(1500, 8000))
            seqs.append(_seq(rng, n, gc))
            lengths.append(n)
            depth.append(_depth(rng, means, n))
            genome.append(g)
    n_el = len(seqs)
    for g, (gc, means) in GENOMES.items():
        for _ in range(n_short):
            n = int(rng.integers(500, 1000))
            seqs.append(_seq(rng, n, gc))
            lengths.append(n)
            depth.append(_depth(rng, means, n))
            genome.append(g)
    genome = np.array(genome)
    idx = np.arange(len(seqs))
    long_a = idx[(genome == "A") & (idx < n_el)]
    bins = [long_a[: len(long_a) - split_a], idx[(genome == "B") & (idx < n_el)]]
    pool = [("L0.0", idx[(genome == "C") & (idx < n_el)])]
    if split_a:
        pool.append(("L0.1", long_a[len(long_a) - split_a :]))
    return {
        "seqs": seqs,
        "lengths": np.array(lengths),
        "samples": np.zeros(len(seqs), dtype=np.int64),
        "depth": np.array(depth),
        "n_eligible": n_el,
        "bins": bins,
        "pool": pool,
        "markers": sparse.csr_matrix((n_el, 4), dtype=np.int32),
        "genome": genome,
    }


def _run(c, **params):
    return recruit(c["seqs"], c["lengths"], c["samples"], c["depth"], c["n_eligible"], c["bins"],
                   c["pool"], c["markers"], RecruitParams(**params))  # fmt: skip


def test_short_contigs_join_their_genome_and_the_unbinned_genome_stays_out():
    c = community()
    res = _run(c, alpha=0.05)
    g = c["genome"]
    short = np.arange(c["n_eligible"], len(g))
    to_a = [r for r in short if g[r] == "A" and res.bin_of.get(r) == 0]
    to_b = [r for r in short if g[r] == "B" and res.bin_of.get(r) == 1]
    assert len(to_a) >= 0.6 * 60 and len(to_b) >= 0.6 * 60
    wrong = [r for r, b in res.bin_of.items() if g[r] != ("A", "B")[b]]
    assert len(wrong) <= 3  # C, with no bin, is explained by its background component
    assert all(res.kind[r] == "recruited" for r in res.bin_of)
    assert res.stats["background_components"] == 1 and res.stats["fused_components"] == 0
    assert res.stats["recruited_below_floor"] == len(to_a) + len(to_b) + sum(
        1 for r in wrong if r >= c["n_eligible"]
    )


def test_split_genome_is_fused_into_its_bin():
    c = community(split_a=60)
    res = _run(c, fusion="d0")
    left_out = c["pool"][1][1]
    assert all(res.bin_of.get(int(r)) == 0 and res.kind[int(r)] == "fused" for r in left_out)
    assert not any(res.bin_of.get(int(r)) is not None for r in c["pool"][0][1])  # C stays out
    off = _run(c, fusion="off")
    assert off.stats["fused_components"] == 0


def test_marker_conflicts_refuse_a_recruit():
    c = community(split_a=60)
    # The left-out A contigs carry family 0, which bin A already has: fusion "d0" refuses
    # them, and recruitment refuses each contig that carries the family.
    rows = np.concatenate([c["bins"][0][:1], c["pool"][1][1]])
    ones = np.ones(len(rows), dtype=np.int32)
    family = np.zeros(len(rows), dtype=int)
    c["markers"] = sparse.csr_matrix((ones, (rows, family)), shape=(c["n_eligible"], 4))
    res = _run(c, fusion="d0")
    assert res.stats["fused_components"] == 0
    assert not any(int(r) in res.bin_of for r in c["pool"][1][1])


def test_recruitment_is_deterministic_and_validated():
    c = community(n_long=250, seed=4)
    a, b = _run(c), _run(c)
    assert a.bin_of == b.bin_of and a.stats["margins"] == b.stats["margins"]
    with pytest.raises(ValueError):
        RecruitParams(fusion="maybe")
    with pytest.raises(ValueError):
        RecruitParams(alpha=0)
    assert band_of(np.array([500, 999, 1000, 4999, 5000])).tolist() == [0, 1, 2, 4, 5]


def test_config_keys_and_digest():
    base = Config(method="v0")
    assert base.digest() == Config(method="v0", recruit="off").digest()  # added keys at default
    assert Config(method="v0", recruit="likelihood").digest() != base.digest()
    assert base.digest() == Config(method="v0", recruit_composition_alpha=0.0).digest()
    assert Config(method="v0", recruit="likelihood", recruit_fusion="union",
                  recruit_composition_alpha=0.05).recruit_params().fusion == "union"  # fmt: skip
    assert Config(method="v0", recruit="learned").recruit_params().recruiter == "learned"
    with pytest.raises(ValueError):
        Config(method="v0", recruit="learned", recruit_composition_alpha=0.05)
    with pytest.raises(ValueError):
        Config(method="v0", recruit="greedy")
    with pytest.raises(ValueError):
        Config(method="v0", min_contig_length=1000, recruit_min_contig_length=1500)
    with pytest.raises(ValueError):
        Config(method="v0", recruit="likelihood", recruit_fusion="d9")
    with pytest.raises(ValueError):
        Config(recruit="likelihood")  # not a key of the floor method
    assert Config(method="v0", min_contig_length=1000, recruit="likelihood",
                  recruit_min_contig_length=500).read_floor() == 500  # fmt: skip
    assert Config(method="v0", min_contig_length=1000).read_floor() == 1000


def test_v0_runs_with_recruitment(marker_community, test_panel, tmp_path):
    config = Config(method="v0", min_contig_length=1000, markers="test-panel", knn_k=10,
                    leiden_percentiles=(100,), leiden_bandwidths=(0.5, 1.0),
                    leiden_resolutions=(0.05, 1.0), singleton_min_bp=5500, min_bin_bp=0,
                    recruit="likelihood", recruit_min_contig_length=500)  # fmt: skip
    out = tmp_path / "out"
    result = run(marker_community["contigs"], marker_community["depth"], config, out,
                 refs_dir=marker_community["root"])  # fmt: skip
    stats = result.stats["recruit"]
    assert stats["universe_contigs"] == result.stats["contigs_eligible"]
    assert "margins" in stats and "seconds" in stats
    record = json.loads((out / "run.json").read_text())
    assert record["config"]["recruit"] == "likelihood"


def test_union_fusion_takes_a_split_piece_that_shares_a_marker_family():
    # The left-out A contigs carry family 0, which bin A has too: "d0" refuses the piece,
    # "union" takes it (fusion by recruitment allows two shared families) and leaves C out.
    # Fusion by recruitment is relative: C's members must have another component to prefer
    # (here C is two pool candidates, as a genome without a bin usually is in the pool).
    c = community(split_a=60)
    c_rows = c["pool"][0][1]
    left_out = c["pool"][1][1]
    c["pool"] = [("L0.0", c_rows[::2]), ("L0.2", c_rows[1::2]), c["pool"][1]]
    rows = np.concatenate([c["bins"][0][:1], left_out[:1]])
    c["markers"] = sparse.csr_matrix((np.ones(2, dtype=np.int32), (rows, [0, 0])),
                                     shape=(c["n_eligible"], 4))  # fmt: skip
    assert _run(c, fusion="d0").stats["fused_components"] == 0
    res = _run(c, fusion="union")
    assert res.stats["fused_components"] == 1
    assert all(res.bin_of.get(int(r)) == 0 and res.kind[int(r)] == "fused" for r in left_out)
    assert not any(int(r) in res.bin_of for r in c_rows)
    strict = _run(c, fusion="union", fusion_max_shared=0, fusion_max_shape_asm=0.0)
    assert strict.stats["fused_components"] == 0


def test_composition_gate_keeps_the_genomes_recruits_and_is_calibrated():
    c = community()
    plain, gated = _run(c, alpha=0.05), _run(c, alpha=0.05, alpha_composition=0.05)
    assert "composition_limits" in gated.stats and "composition_limits" not in plain.stats
    g = c["genome"]
    right = [r for r, b in gated.bin_of.items() if g[r] == ("A", "B")[b]]
    assert len(right) >= 0.6 * 120
    assert all(g[r] == ("A", "B")[b] for r, b in gated.bin_of.items() if r not in plain.bin_of)
    with pytest.raises(ValueError):
        RecruitParams(alpha_composition=1.0)
    with pytest.raises(ValueError):
        RecruitParams(fusion_min_share=0)


def test_learned_recruiter_takes_short_contigs_and_refuses_the_unbinned_genome():
    c = community()
    res = _run(c, recruiter="learned", learned_alpha=0.05)
    g = c["genome"]
    assert "learned_thresholds" in res.stats and "margins" not in res.stats
    right = [r for r, b in res.bin_of.items() if g[r] == ("A", "B")[b]]
    wrong = [r for r, b in res.bin_of.items() if g[r] != ("A", "B")[b]]
    assert len(right) >= 0.5 * 120 and len(wrong) <= 3
    again = _run(c, recruiter="learned", learned_alpha=0.05)
    assert again.bin_of == res.bin_of  # deterministic
    with pytest.raises(ValueError):
        RecruitParams(recruiter="learned", alpha_composition=0.05)
    with pytest.raises(ValueError):
        RecruitParams(recruiter="deep")


def test_fragment_views_of_the_shortest_members():
    # With the graph's floor at 500 bp, bins hold members as short as a fragment (E065).
    from binner import recruit as R
    from binner.learned import VIEWS, _bank

    rng = np.random.default_rng(0)
    lengths = np.array([500, 501, 900, 4000])
    u = R.Universe(lengths, np.zeros(4, int), np.zeros((4, 136), np.float32), np.ones((4, 2)),
                   np.zeros(4, int), 4)  # fmt: skip
    bank = _bank(u, [_seq(rng, n, 0.5) for n in lengths], np.arange(4), rng)
    assert len(bank["length"]) == 4 * VIEWS
    assert (bank["length"] >= 499).all()  # exp(log 500) may round down by one
    assert (bank["length"] <= np.minimum(2500, lengths[bank["parent"]])).all()
    assert bank["kmer4"].sum(axis=1).tolist() == (bank["length"] - 3).tolist()


def test_softmax_training_learns_separable_classes():
    from binner.learned import predict, train

    rng = np.random.default_rng(0)
    y = rng.integers(0, 3, 20000)
    x = rng.normal(0, 1, (20000, 5)) + np.eye(3, 5)[y] * 4.0
    w, b = train(lambda epoch: x, y, 3, 5, np.random.default_rng(1))
    choice, gap = predict(w, b, x)
    assert (choice == y).mean() > 0.97 and (gap > 0).all()
