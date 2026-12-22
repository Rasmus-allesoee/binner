"""Tests for binner.encoder (E072): inputs, training determinism, samples apart, v0's stage."""

from __future__ import annotations

import json

import numpy as np
import pytest

from binner.encoder import EncoderParams, embed, must_link_threshold, read_split_depth
from binner.pipeline import Config, run

FAST = EncoderParams(epochs=2, max_negatives=600, batch_size=32, train_min_length=1000,
                     must_link_min_length=1000)  # fmt: skip


def community(seed: int, n: int = 60, samples: int = 2):
    """n random contigs per sample over three depth levels; halves equal to the whole."""
    rng = np.random.default_rng(seed)
    seqs, h1, h2, labels = [], [], [], []
    for s in range(samples):
        for i in range(n):
            g = i % 3
            length = int(rng.integers(1000, 6000))
            seqs.append("".join(rng.choice(list("ACGT"), length, p=[0.2, 0.3, 0.3, 0.2]
                                           if g else [0.3, 0.2, 0.2, 0.3])))  # fmt: skip
            depth = np.array([5.0, 20.0, 60.0])[g] * rng.lognormal(0, 0.1, 3)
            h1.append(depth * rng.lognormal(0, 0.05, 3))
            h2.append(depth * rng.lognormal(0, 0.05, 3))
            labels.append(s)
    return seqs, np.array(h1), np.array(h2), np.array(labels)


def test_must_link_threshold_is_semibin2s():
    lengths = np.array([1000] * 98 + [50_000, 60_000])
    assert must_link_threshold(lengths) == 4000  # 2% of the bp lies below 1,000: the floor
    assert must_link_threshold(np.array([5000, 6000, 7000])) == 5000  # the first above 2%
    with pytest.raises(ValueError, match="no training"):
        must_link_threshold(np.array([], dtype=int))


def test_params_are_checked():
    with pytest.raises(ValueError):
        EncoderParams(epochs=0)
    with pytest.raises(ValueError):
        EncoderParams(lr_decay=1.5)


def test_embedding_is_deterministic_and_each_sample_is_its_own():
    seqs, h1, h2, samples = community(1)
    x, stats = embed(seqs, h1, h2, samples, ("S1", "S2"), FAST, threads=1)
    assert x.shape == (len(seqs), 100) and x.dtype == np.float32 and np.isfinite(x).all()
    again, _ = embed(seqs, h1, h2, samples, ("S1", "S2"), FAST, threads=1)
    np.testing.assert_array_equal(x, again)
    # S2's embedding is the same with or without S1 beside it (same seed per training).
    only = samples == 1
    alone, _ = embed([s for s, k in zip(seqs, only, strict=True) if k], h1[only], h2[only],
                     np.zeros(only.sum(), dtype=int), ("S2",), FAST, threads=1)  # fmt: skip
    np.testing.assert_array_equal(x[only], alone)
    info = stats["trainings"]["S2"]
    assert info["contigs"] == 60 and info["positives"] > 0
    assert info["negatives_per_epoch"] == min(1000 * info["positives"], 600)
    assert stats["workers"] == 1


def test_joint_model_and_parallel_trainings():
    seqs, h1, h2, samples = community(2)
    joint, stats = embed(seqs, h1, h2, samples, ("S1", "S2"), EncoderParams(
        **{**FAST.__dict__, "joint": True}), threads=1)  # fmt: skip
    assert list(stats["trainings"]) == ["all"] and np.isfinite(joint).all()
    serial, _ = embed(seqs, h1, h2, samples, ("S1", "S2"), FAST, threads=1)
    parallel, stats = embed(seqs, h1, h2, samples, ("S1", "S2"), FAST, threads=2)
    assert stats["workers"] == 2 and stats["threads_per_training"] == 1
    np.testing.assert_array_equal(serial, parallel)


def test_too_few_training_contigs():
    seqs, h1, h2, samples = community(3, n=1, samples=1)
    with pytest.raises(ValueError, match="fewer than 2 contigs"):
        embed(seqs, h1, h2, samples, ("S1",), FAST)


def test_read_split_depth_checks_pairs(tmp_path):
    good = tmp_path / "good.tsv"
    good.write_text("contig_id\tA_h1\tA_h2\tB_h1\tB_h2\nc1\t1\t2\t3\t4\nc2\t5\t6\t7\t8\n")
    h1, h2, names = read_split_depth(good, ["c2", "c1"])
    assert names == ["A", "B"]
    assert h1.tolist() == [[5, 7], [1, 3]] and h2.tolist() == [[6, 8], [2, 4]]
    bad = tmp_path / "bad.tsv"
    bad.write_text("contig_id\tA_h1\tB_h2\nc1\t1\t2\n")
    with pytest.raises(ValueError, match="pair"):
        read_split_depth(bad, ["c1"])


def write_split_depth(depth_path, out):
    """A split depth table whose halves equal the depth table's plain columns."""
    from binner.io import read_depth

    table = read_depth(depth_path)
    cols = [c for c in table.samples if not c.endswith("_asm_em")]
    with open(out, "w") as fh:
        fh.write("\t".join(["contig_id", *(f"{c}_h{h}" for c in cols for h in (1, 2))]) + "\n")
        for c, row in zip(table.contigs, table.values, strict=True):
            vals = [row[table.samples.index(s)] for s in cols for _ in (1, 2)]
            fh.write("\t".join([c, *(f"{v:.6f}" for v in vals)]) + "\n")
    return out


def test_v0_with_the_encoder_stage(multisplit_community, multisplit_panel, tmp_path):
    from test_multisplit import SC, small

    split = write_split_depth(multisplit_community["depth"], tmp_path / "split.tsv")
    config = small(**SC, features="encoder", encoder_epochs=2, encoder_max_negatives=600,
                   encoder_train_min_length=1000)  # fmt: skip
    result = run(multisplit_community["contigs"], multisplit_community["depth"], config,
                 tmp_path / "out", refs_dir=multisplit_community["root"], separator="C",
                 split_depth_path=split)  # fmt: skip
    assert result.binning
    features = result.stats["features"]
    assert features["source"] == "encoder" and set(features["trainings"]) == {"S1", "S2"}
    with np.load(tmp_path / "out" / "embedding.npz") as npz:
        assert npz["x"].shape == (len(npz["ids"]), 100)
    record = json.loads((tmp_path / "out" / "run.json").read_text())
    assert record["inputs"]["split_depth"]["path"] == str(split)
    # The split depth goes only with features: encoder, and is required by it.
    with pytest.raises(ValueError, match="split depth"):
        run(multisplit_community["contigs"], multisplit_community["depth"], config,
            tmp_path / "x", refs_dir=multisplit_community["root"], separator="C")  # fmt: skip
    with pytest.raises(ValueError, match="does not set features: encoder"):
        run(multisplit_community["contigs"], multisplit_community["depth"], small(**SC),
            tmp_path / "y", refs_dir=multisplit_community["root"], separator="C",
            split_depth_path=split)  # fmt: skip


def test_encoder_keys_leave_old_digests_alone():
    assert Config(method="v0").digest() == Config(method="v0", encoder_epochs=15).digest()
    assert Config(method="v0").digest() != Config(method="v0", encoder_epochs=5).digest()
    assert Config(method="v0").digest() == Config(method="v0", encoder_batch_size=2048).digest()
    assert Config(method="v0", encoder_batch_size=512).encoder_params().batch_size == 512
    with pytest.raises(ValueError, match="encoder_joint"):
        Config(method="v0", encoder_joint=1)
    with pytest.raises(ValueError, match="features"):
        Config(method="v0", features="other")


def test_cache_reuses_finished_trainings(tmp_path):
    seqs, h1, h2, samples = community(4)
    plain, _ = embed(seqs, h1, h2, samples, ("S1", "S2"), FAST, threads=1)
    first, stats1 = embed(seqs, h1, h2, samples, ("S1", "S2"), FAST, threads=1, cache_dir=tmp_path)
    second, stats2 = embed(seqs, h1, h2, samples, ("S1", "S2"), FAST, threads=1, cache_dir=tmp_path)
    np.testing.assert_array_equal(plain, first)
    np.testing.assert_array_equal(first, second)
    assert {t["cache"] for t in stats1["trainings"].values()} == {"miss"}
    assert {t["cache"] for t in stats2["trainings"].values()} == {"hit"}
    assert len(list(tmp_path.glob("encoder-*.npz"))) == 2 and not list(tmp_path.glob("*.ckpt"))


def test_a_resumed_training_equals_an_uninterrupted_one(tmp_path):
    from binner.encoder import _inputs, _train_and_embed

    seqs, h1, h2, _ = community(5, samples=1)
    whole, trains, halves, _ = _inputs(seqs, h1, h2, FAST)
    full, _ = _train_and_embed(whole, trains, halves, FAST, 1)
    ckpt = tmp_path / "t.ckpt"
    one = EncoderParams(**{**FAST.__dict__, "epochs": 1})
    _train_and_embed(whole, trains, halves, one, 1, ckpt)  # stops after epoch 1, as if reclaimed
    resumed, info = _train_and_embed(whole, trains, halves, FAST, 1, ckpt)
    assert info["resumed_at_epoch"] == 1
    np.testing.assert_array_equal(full, resumed)
