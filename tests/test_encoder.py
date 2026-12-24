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
        assert npz["x"].shape == (len(npz["ids"]), 100) and int(npz["members"]) == 1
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


NTX = EncoderParams(epochs=3, batch_size=16, train_min_length=1000, must_link_min_length=1000,
                    loss="ntxent", augment=True)  # fmt: skip


def test_cache_keys_of_earlier_trainings_stay_the_same():
    # E073 added settings; at their defaults they stay out of the key, so E072's cached
    # trainings are found again.
    import hashlib
    import json as js

    import torch

    from binner.encoder import ADDED_DEFAULTS, _inputs, training_key

    seqs, h1, h2, _ = community(6, samples=1)
    whole, trains, halves, _ = _inputs(seqs, h1, h2, FAST)
    old = {k: v for k, v in FAST.__dict__.items() if k not in ADDED_DEFAULTS}
    h = hashlib.sha256()
    for a in (whole, trains, halves):
        a = np.ascontiguousarray(a)
        h.update(str((a.dtype.str, a.shape)).encode())
        h.update(a.tobytes())
    h.update(js.dumps([old, 1, torch.__version__], sort_keys=True).encode())
    assert training_key(whole, trains, halves, FAST, 1) == h.hexdigest()
    two = EncoderParams(**{**FAST.__dict__, "members": 2})  # a member is keyed by its seed
    assert training_key(whole, trains, halves, two, 1) == h.hexdigest()
    other = EncoderParams(**{**FAST.__dict__, "loss": "ntxent"})
    assert training_key(whole, trains, halves, other, 1) != h.hexdigest()


def test_new_settings_are_checked():
    with pytest.raises(ValueError):
        EncoderParams(members=0)
    with pytest.raises(ValueError):
        EncoderParams(loss="triplet")
    with pytest.raises(ValueError):
        EncoderParams(loss="ntxent", temperature=0)
    with pytest.raises(ValueError, match="augment"):
        EncoderParams(augment=True)  # needs ntxent
    with pytest.raises(ValueError, match="augment"):
        EncoderParams(loss="ntxent", augment=True, joint=True)


def test_ntxent_training_is_deterministic_normalised_and_resumable(tmp_path):
    from binner.encoder import _inputs, _train_ntxent

    seqs, h1, h2, samples = community(7)
    x, stats = embed(seqs, h1, h2, samples, ("S1", "S2"), NTX, threads=1, depth_names=["a", "S1",
                     "S2"])  # fmt: skip
    assert x.shape == (len(seqs), 100) and np.isfinite(x).all()
    np.testing.assert_allclose(np.linalg.norm(x, axis=1), 1.0, atol=1e-5)
    again, _ = embed(seqs, h1, h2, samples, ("S1", "S2"), NTX, threads=1,
                     depth_names=["a", "S1", "S2"])  # fmt: skip
    np.testing.assert_array_equal(x, again)
    info = stats["trainings"]["S1"]
    assert info["loss"] == "ntxent" and info["positives"] == info["contigs_training"]
    assert info["steps"] == 3 * (info["contigs_training"] // 16)
    with pytest.raises(ValueError, match="own depth column"):
        embed(seqs, h1, h2, samples, ("S1", "S2"), NTX, threads=1)
    # Resume after epoch 2 of 3 equals no interruption (a checkpoint every epoch at 3 epochs;
    # the learning rate is flat for the first 10 epochs, so a 2-epoch run stops as if reclaimed).
    one = samples == 0
    s1 = [s for s, k in zip(seqs, one, strict=True) if k]
    whole, trains, halves, _ = _inputs(s1, h1[one], h2[one], NTX)
    full, _ = _train_ntxent(whole, trains, halves, NTX, 1, None, own=1)
    ckpt = tmp_path / "n.ckpt"
    two = EncoderParams(**{**NTX.__dict__, "epochs": 2})
    _train_ntxent(whole, trains, halves, two, 1, ckpt, own=1)
    resumed, info = _train_ntxent(whole, trains, halves, NTX, 1, ckpt, own=1)
    assert info["resumed_at_epoch"] == 2
    np.testing.assert_array_equal(full, resumed)


def test_members_sit_side_by_side_and_member_0_is_the_single_model():
    seqs, h1, h2, samples = community(8)
    single, _ = embed(seqs, h1, h2, samples, ("S1", "S2"), FAST, threads=1)
    two = EncoderParams(**{**FAST.__dict__, "members": 2})
    x, stats = embed(seqs, h1, h2, samples, ("S1", "S2"), two, threads=1)
    assert x.shape == (len(seqs), 200) and stats["members"] == 2
    assert set(stats["trainings"]) == {"S1/m0", "S1/m1", "S2/m0", "S2/m1"}
    assert stats["trainings"]["S1/m1"]["seed"] == 1
    np.testing.assert_array_equal(x[:, :100], single)
    assert not np.array_equal(x[:, 100:], single)


FRG = EncoderParams(epochs=3, batch_size=16, train_min_length=2000, must_link_min_length=2000,
                    loss="ntxent", augment=True, fragments=2)  # fmt: skip


def test_fragments_are_checked():
    with pytest.raises(ValueError, match="fragments"):
        EncoderParams(fragments=2)  # needs ntxent
    with pytest.raises(ValueError, match="fragments"):
        EncoderParams(loss="ntxent", fragments=-1)
    with pytest.raises(ValueError, match="fragments"):
        EncoderParams(loss="ntxent", fragments=2, train_min_length=1500)  # a fragment is >= 1 kb
    assert Config(method="v0").digest() == Config(method="v0", encoder_fragments=0).digest()
    config = Config(method="v0", encoder_loss="ntxent", encoder_fragments=3)
    assert config.encoder_params().fragments == 3


def test_fragment_bank_lengths_and_depth():
    from binner.encoder import _fragments

    seqs, h1, h2, samples = community(9, samples=1)
    kmers, depth, flen, scale = _fragments(seqs, h1, h2, FRG)
    lengths = np.array([len(s) for s in seqs])
    train = np.flatnonzero(lengths >= 2000)
    assert kmers.shape == (2, len(train), 136) and depth.shape == (2, len(train), 3)
    top = np.minimum(2500, lengths[train] // 2)
    assert (flen >= 1000).all() and (flen <= top).all()
    np.testing.assert_allclose(kmers.sum(axis=2), 1.0, atol=1e-4)
    # each fragment's depth is one of its contig's halves'
    for f in range(2):
        one = np.isclose(depth[f], h1[train] + 1e-5).all(axis=1)
        two = np.isclose(depth[f], h2[train] + 1e-5).all(axis=1)
        assert (one | two).all()
    again = _fragments(seqs, h1, h2, FRG)
    np.testing.assert_array_equal(kmers, again[0])


def test_ntxent_with_fragments_is_deterministic_and_keyed_apart(tmp_path):
    from binner.encoder import _inputs, training_key

    seqs, h1, h2, samples = community(10)
    names = ["a", "S1", "S2"]
    x, stats = embed(seqs, h1, h2, samples, ("S1", "S2"), FRG, threads=1, depth_names=names)
    again, _ = embed(seqs, h1, h2, samples, ("S1", "S2"), FRG, threads=1, depth_names=names)
    np.testing.assert_array_equal(x, again)
    assert np.isfinite(x).all()
    plain = EncoderParams(**{**FRG.__dict__, "fragments": 0})
    y, _ = embed(seqs, h1, h2, samples, ("S1", "S2"), plain, threads=1, depth_names=names)
    assert not np.array_equal(x, y)
    whole, trains, halves, _ = _inputs(seqs, h1, h2, FRG)
    keys = {training_key(whole, trains, halves, p, 1) for p in (FRG, plain)}
    assert len(keys) == 2
