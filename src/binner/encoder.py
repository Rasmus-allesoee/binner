"""A contrastive contig encoder trained on each run's own contigs (E071, E072, D053).

Purpose. v0's own features (log TNF and depth with a fixed weight) cut apart genomes whose
depth varies along them across the samples of a real cohort (E070, E071). This stage learns
a representation instead, as SemiBin2 2.6.1's multi-sample self-supervised model does
(`self_supervised_model.train_self`, reimplemented and checked against its saved model in
E071), and v0 clusters the embedding.

Inputs.
- The eligible contigs' sequences, and each contig's sample (v0's multi-split index; one
  sample without a separator).
- Split depth: each contig's two halves' depth in every sample (`read_split_depth`; made by
  `binner depth sample --halves`). The halves are the first `len // 2` bases and the rest.
- `EncoderParams`.

Model and training, per sample (or once for all samples with `joint`):
- Input per contig: its 136 canonical 4-mer frequencies (counts + 1e-5, normalized), then its
  depth in every sample, the mean of its two halves. Each depth column (halves + 1e-5) is
  divided by ceil(mean / 100) x 100 over the halves of the training contigs.
- Training contigs are those of at least `train_min_length`. Positives (must-links) are the
  two halves of every training contig of at least the must-link threshold (the length below
  which 2% of the training bp lies, at least 4,000), each half with its own 4-mers and depth.
  Negatives (cannot-links) are random pairs of distinct training contigs, min(1000 x
  positives, `max_negatives`) per epoch, drawn anew every epoch.
- An MLP (inputs -> 512 -> 512 -> 100; batch norm, leaky ReLU, dropout 0.2). Loss: squared
  distance for positives, squared hinge at distance 1 for negatives. Adam (1e-3), learning
  rate x 0.9 per epoch, shuffled batches of `batch_size` (the last partial batch dropped).
- Every training gets the same seed (torch and numpy), so a sample's embedding does not
  depend on the other samples or on the order the trainings run in.
- Every contig of the sample is embedded by its model in evaluation mode.

Output: a float32 matrix, 100 columns, one row per contig in input order.

Trainings run in parallel processes (spawned) when there are threads for more than one;
each process gets an equal share of the threads. Results can differ in the last bits with
the thread count (PyTorch's CPU kernels).

Cache and resume (with a cache folder): a training's key is the SHA-256 of its input arrays,
settings, thread count and PyTorch version. A finished training's embedding is kept as
`encoder-<key>.npz` and reused; an unfinished one saves a checkpoint after every epoch
(`encoder-<key>.ckpt`: model, optimizer, scheduler and both random states), and a new run
with the same key continues from it with the same result as an uninterrupted run.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from binner.features.composition import kmer_frequencies

PSEUDO = 1e-5
EMBEDDING_DIM = 100
HIDDEN = 512


@dataclass(frozen=True)
class EncoderParams:
    """Training settings; the defaults are SemiBin2 2.6.1's (E071)."""

    epochs: int = 15
    max_negatives: int = 4_000_000
    batch_size: int = 2048
    learning_rate: float = 1e-3
    lr_decay: float = 0.9
    train_min_length: int = 2500
    must_link_min_length: int = 4000
    joint: bool = False  # one model for all samples' contigs
    seed: int = 0

    def __post_init__(self) -> None:
        if self.epochs < 1 or self.max_negatives < 0 or self.batch_size < 2:
            raise ValueError("encoder: epochs >= 1, max_negatives >= 0 and batch_size >= 2")
        if not 0 < self.lr_decay <= 1 or self.learning_rate <= 0:
            raise ValueError("encoder: learning_rate > 0 and lr_decay in (0, 1]")


def must_link_threshold(lengths: np.ndarray, minimum: int = 4000) -> int:
    """SemiBin2's `get_must_link_threshold`: 2% of the bp lies below it, at least `minimum`."""
    x = np.sort(np.asarray(lengths))
    if not len(x):
        raise ValueError("encoder: no training contigs")
    frac = np.cumsum(x) / x.sum()
    return int(max(minimum, x[np.argmax(frac > 0.02)]))


def read_split_depth(path, ids) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Each contig's first-half and second-half depth per sample, for `ids` in order.

    The table is a depth table (`contig_id` then columns) whose columns come in pairs
    `<sample>_h1`, `<sample>_h2`. Returns (h1, h2, sample names), h1 and h2 n x samples.
    """
    from binner.io import read_depth

    table = read_depth(path)
    cols = list(table.samples)
    if not cols or len(cols) % 2:
        raise ValueError(f"{path}: split depth needs <sample>_h1, <sample>_h2 column pairs")
    names = []
    for a, b in zip(cols[0::2], cols[1::2], strict=True):
        if not (a.endswith("_h1") and b.endswith("_h2") and a[:-3] == b[:-3]):
            raise ValueError(f"{path}: columns {a!r}, {b!r} are not a <sample>_h1/_h2 pair")
        names.append(a[:-3])
    rows = table.rows(ids)
    return rows[:, 0::2].astype(np.float64), rows[:, 1::2].astype(np.float64), names


def _inputs(seqs, h1, h2, params: EncoderParams):
    """One training set's arrays: whole-contig inputs, training mask and positive halves."""
    lengths = np.array([len(s) for s in seqs], dtype=np.int64)
    h1 = h1 + PSEUDO
    h2 = h2 + PSEUDO
    trains = lengths >= params.train_min_length
    if trains.sum() < 2:
        raise ValueError(
            f"encoder: fewer than 2 contigs of at least {params.train_min_length} bp to train on"
        )
    scale = np.ceil(np.vstack([h1[trains], h2[trains]]).mean(axis=0) / 100) * 100
    h1, h2 = h1 / scale, h2 / scale
    whole = np.hstack([kmer_frequencies(seqs, 4, PSEUDO), (h1 + h2) / 2]).astype(np.float32)
    threshold = must_link_threshold(lengths[trains], params.must_link_min_length)
    long_ = np.flatnonzero(trains & (lengths >= threshold))
    half_seqs, half_depth = [], []
    for i in long_:
        cut = len(seqs[i]) // 2
        half_seqs += [seqs[i][:cut], seqs[i][cut:]]
        half_depth += [h1[i], h2[i]]
    if half_seqs:
        halves = np.hstack([kmer_frequencies(half_seqs, 4, PSEUDO), np.stack(half_depth)])
    else:
        halves = np.zeros((0, whole.shape[1]))
    info = {
        "contigs": int(len(seqs)),
        "contigs_training": int(trains.sum()),
        "must_link_threshold": threshold,
        "positives": int(len(long_)),
    }
    return whole, trains, halves.astype(np.float32), info


def _model(n_features: int):
    from torch import nn

    return nn.Sequential(
        nn.Linear(n_features, HIDDEN), nn.BatchNorm1d(HIDDEN), nn.LeakyReLU(), nn.Dropout(0.2),
        nn.Linear(HIDDEN, HIDDEN), nn.BatchNorm1d(HIDDEN), nn.LeakyReLU(), nn.Dropout(0.2),
        nn.Linear(HIDDEN, EMBEDDING_DIM),
    )  # fmt: skip


def _train_and_embed(whole, trains, halves, params: EncoderParams, threads: int,
                     checkpoint: Path | None = None):  # fmt: skip
    """Train one model on a training set (see the module docstring); embed every row.

    With `checkpoint`, the state is saved there after every epoch, and training continues
    from it when it exists.
    """
    import torch

    previous = torch.get_num_threads()
    torch.set_num_threads(max(1, threads))
    try:
        t0 = time.perf_counter()
        torch.manual_seed(params.seed)
        rng = np.random.default_rng(params.seed)
        train = whole[trains]
        n, n_pos = len(train), len(halves) // 2
        model = _model(whole.shape[1])
        opt = torch.optim.Adam(model.parameters(), lr=params.learning_rate)
        sched = torch.optim.lr_scheduler.StepLR(opt, step_size=1, gamma=params.lr_decay)
        n_neg = min(n_pos * 1000, params.max_negatives)
        # Pairs index two sources: training contigs, then positive halves (first halves on
        # the left, second halves on the right); gathered batch by batch.
        left_src = np.vstack([train, halves[0::2]])
        right_src = np.vstack([train, halves[1::2]])
        pos = n + np.arange(n_pos)
        label = np.zeros(n_neg + n_pos, dtype=np.float64)
        label[n_neg:] = 1.0
        steps, first_epoch, earlier = 0, 0, 0.0
        if checkpoint is not None and checkpoint.exists():
            state = torch.load(checkpoint, weights_only=False)
            model.load_state_dict(state["model"])
            opt.load_state_dict(state["opt"])
            sched.load_state_dict(state["sched"])
            rng.bit_generator.state = state["rng"]
            torch.set_rng_state(state["torch_rng"])
            first_epoch, steps, earlier = state["epoch"] + 1, state["steps"], state["seconds"]
        for epoch in range(first_epoch, params.epochs):
            i1 = rng.integers(0, n, n_neg)
            i2 = (i1 + 1 + rng.integers(0, n - 1, n_neg)) % n
            left = np.concatenate([i1, pos])
            right = np.concatenate([i2, pos])
            order = rng.permutation(len(left))
            model.train()
            for s in range(0, len(order) - params.batch_size + 1, params.batch_size):
                idx = order[s : s + params.batch_size]
                e1 = model(torch.from_numpy(left_src[left[idx]]))
                e2 = model(torch.from_numpy(right_src[right[idx]]))
                y = torch.from_numpy(label[idx])
                d = torch.norm(e1.double() - e2.double(), p=2, dim=1)
                loss = torch.mean(y * d.square() + (1 - y) * torch.relu(1 - d).square())
                opt.zero_grad()
                loss.backward()
                opt.step()
                steps += 1
            sched.step()
            if checkpoint is not None:
                tmp = checkpoint.with_suffix(".tmp")
                torch.save({"model": model.state_dict(), "opt": opt.state_dict(),
                            "sched": sched.state_dict(), "rng": rng.bit_generator.state,
                            "torch_rng": torch.get_rng_state(), "epoch": epoch, "steps": steps,
                            "seconds": earlier + time.perf_counter() - t0}, tmp)  # fmt: skip
                os.replace(tmp, checkpoint)
        t1 = time.perf_counter()
        model.eval()
        with torch.no_grad():
            emb = model(torch.from_numpy(whole)).numpy().astype(np.float32)
    finally:
        torch.set_num_threads(previous)
    if not np.all(np.isfinite(emb)):
        raise ValueError("encoder: non-finite embedding")
    info = {
        "negatives_per_epoch": int(n_neg), "steps": steps,
        "train_seconds": round(earlier + t1 - t0, 1), "resumed_at_epoch": first_epoch,
    }  # fmt: skip
    return emb, info


def training_key(whole, trains, halves, params: EncoderParams, threads: int) -> str:
    """SHA-256 of a training's inputs, settings, thread count and PyTorch version."""
    import torch

    h = hashlib.sha256()
    for a in (whole, trains, halves):
        a = np.ascontiguousarray(a)
        h.update(str((a.dtype.str, a.shape)).encode())
        h.update(a.tobytes())
    h.update(json.dumps([params.__dict__, threads, torch.__version__], sort_keys=True).encode())
    return h.hexdigest()


def _task(seqs, h1, h2, params: EncoderParams, threads: int, cache_dir=None):
    t0 = time.perf_counter()
    whole, trains, halves, info = _inputs(seqs, h1, h2, params)
    info["inputs_seconds"] = round(time.perf_counter() - t0, 1)
    checkpoint = done = None
    if cache_dir is not None:
        key = training_key(whole, trains, halves, params, threads)[:32]
        Path(cache_dir).mkdir(parents=True, exist_ok=True)
        done = Path(cache_dir) / f"encoder-{key}.npz"
        checkpoint = Path(cache_dir) / f"encoder-{key}.ckpt"
        if done.exists():
            with np.load(done, allow_pickle=False) as npz:
                emb, cached = npz["x"], json.loads(str(npz["info"]))
            return emb, info | cached | {"cache": "hit"}
    emb, train_info = _train_and_embed(whole, trains, halves, params, threads, checkpoint)
    if done is not None:
        tmp = done.with_suffix(".tmp.npz")
        np.savez(tmp, x=emb, info=json.dumps(train_info))
        os.replace(tmp, done)
        checkpoint.unlink(missing_ok=True)
        train_info["cache"] = "miss"
    return emb, info | train_info


def embed(seqs, h1, h2, samples, sample_names, params: EncoderParams, threads: int = 1,
          cache_dir=None):  # fmt: skip
    """The embedding of every contig (n x 100, float32) and per-training statistics.

    `samples` is each contig's sample index into `sample_names`; with `params.joint` one
    model is trained on all contigs, otherwise one per sample. With `cache_dir`, finished
    trainings are reused and unfinished ones resume (see the module docstring).
    """
    samples = np.asarray(samples)
    if params.joint:
        groups = [("all", np.arange(len(seqs)))]
    else:
        groups = [(sample_names[s], np.flatnonzero(samples == s)) for s in range(len(sample_names))]
        groups = [(name, idx) for name, idx in groups if len(idx)]
    workers = max(1, min(len(groups), threads))
    per = max(1, threads // workers)
    tasks = [([seqs[i] for i in idx], h1[idx], h2[idx], params, per, cache_dir)
             for _, idx in groups]  # fmt: skip
    if workers == 1:
        results = [_task(*t) for t in tasks]
    else:
        with ProcessPoolExecutor(workers, mp_context=get_context("spawn")) as pool:
            results = list(pool.map(_task, *zip(*tasks, strict=True)))
    x = np.zeros((len(seqs), EMBEDDING_DIM), dtype=np.float32)
    stats = {"trainings": {}, "workers": workers, "threads_per_training": per}
    for (name, idx), (emb, info) in zip(groups, results, strict=True):
        x[idx] = emb
        stats["trainings"][name] = info
    return x, stats
