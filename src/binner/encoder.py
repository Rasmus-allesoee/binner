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

In-batch training (`loss="ntxent"`, E073), after COMEBin's contrastive loss within the same
inputs and MLP: every training contig gives three views, the whole contig and its two halves
(each half with its own 4-mers and depth); each epoch every training contig contributes one
random pair of its views, and batches of `batch_size` contigs (the last partial batch dropped)
are scored by NT-Xent: the cosine similarity of the L2-normalised outputs over `temperature`,
each view's positive being its pair's other view and its negatives every other view in the
batch. AdamW (`learning_rate`, weight decay 1e-4), constant for 10 epochs, then cosine decay to
zero. With `augment`, the second view of each pair gets E071's depth augmentation: each other
sample's depth is lowered with probability 0.5 by a factor exp(-|N(0, 0.5)|), and the training
sample's own depth is jittered by exp(N(0, 0.1)). The embedding is L2-normalised.

Short-fragment views (`fragments` > 0, E076): every training contig also gets `fragments`
views cut from it once (a fixed bank, seeded): a length log-uniform in [1,000, min(2,500,
length / 2)] bp and a uniform start, with the fragment's own 4-mers. A fragment's depth is that
of the half holding its midpoint, re-sampled every epoch at the fragment's length (reads per
column ~ Poisson(depth x length / 150), then back to depth): short contigs carry noisy 4-mers
and noisy depth, and the default views (halves of >= 2.5 kb contigs) never show the model
those. Each epoch a contig's pair is one long view (the whole contig or a half) and one other
view (a half or a fragment, not the same view); `augment` applies to the second as above.

Ensembles (`members` > 1, E073): each sample gets `members` models, member m trained with seed
`seed + m` (member 0 is the single model's training); their embeddings sit side by side.

Output: a float32 matrix, 100 x `members` columns, one row per contig in input order.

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
LOSSES = ("hinge", "ntxent")
NTXENT_WARMUP = 10  # epochs at the full learning rate before the cosine decay
# Settings added after trainings were cached: at these values they stay out of the cache
# key, so the earlier keys stay valid.
ADDED_DEFAULTS = {
    "members": 1,
    "loss": "hinge",
    "temperature": 0.1,
    "augment": False,
    "fragments": 0,
}
FRAGMENT_MIN = 1000  # E076: short-fragment views, from 1 kb ...
FRAGMENT_MAX = 2500  # ... to 2.5 kb (and at most half the contig)
READ_LENGTH = 150.0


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
    members: int = 1  # E073: models per training set (seeds seed, seed + 1, ...)
    loss: str = "hinge"  # E073: hinge (SemiBin2's pairs) | ntxent (in-batch, as COMEBin)
    temperature: float = 0.1  # ntxent
    augment: bool = False  # ntxent: E071's depth augmentation on one view of each pair
    fragments: int = 0  # ntxent (E076): short-fragment views per training contig

    def __post_init__(self) -> None:
        if self.epochs < 1 or self.max_negatives < 0 or self.batch_size < 2:
            raise ValueError("encoder: epochs >= 1, max_negatives >= 0 and batch_size >= 2")
        if not 0 < self.lr_decay <= 1 or self.learning_rate <= 0:
            raise ValueError("encoder: learning_rate > 0 and lr_decay in (0, 1]")
        if self.members < 1 or self.loss not in LOSSES or self.temperature <= 0:
            raise ValueError(f"encoder: members >= 1, loss in {LOSSES}, temperature > 0")
        if self.augment and (self.loss != "ntxent" or self.joint):
            raise ValueError("encoder: augment needs the ntxent loss and a model per sample")
        frag = self.fragments
        if not isinstance(frag, int) or isinstance(frag, bool) or frag < 0:
            raise ValueError("encoder: fragments must be an integer >= 0")
        if self.fragments and (self.loss != "ntxent" or self.train_min_length < 2 * FRAGMENT_MIN):
            raise ValueError("encoder: fragments need the ntxent loss and training contigs of "
                             f"at least {2 * FRAGMENT_MIN} bp")  # fmt: skip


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
    if params.loss == "ntxent":  # every training contig's halves are two of its views
        long_ = np.flatnonzero(trains)
    else:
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


def _fragments(seqs, h1, h2, params: EncoderParams):
    """The short-fragment views' bank (E076): 4-mers, raw depth and length, per fragment.

    Returns arrays of shape (fragments, training contigs, 136), (fragments, training contigs,
    depth columns) and (fragments, training contigs), in training order, and the depth scale
    of `_inputs`. The depth is the containing half's (with the pseudocount), unscaled.
    """
    lengths = np.array([len(s) for s in seqs], dtype=np.int64)
    h1 = h1 + PSEUDO
    h2 = h2 + PSEUDO
    trains = np.flatnonzero(lengths >= params.train_min_length)
    scale = np.ceil(np.vstack([h1[trains], h2[trains]]).mean(axis=0) / 100) * 100
    rng = np.random.default_rng([params.seed, 76])
    kmers, depth, flen = [], [], []
    for _ in range(params.fragments):
        fs, fd, fl = [], [], []
        for i in trains:
            n = lengths[i]
            top = min(FRAGMENT_MAX, n // 2)
            size = int(np.exp(rng.uniform(np.log(FRAGMENT_MIN), np.log(top))))
            start = int(rng.integers(0, n - size + 1))
            fs.append(seqs[i][start : start + size])
            fd.append(h1[i] if start + size // 2 < n // 2 else h2[i])
            fl.append(size)
        kmers.append(kmer_frequencies(fs, 4, PSEUDO))
        depth.append(np.array(fd))
        flen.append(np.array(fl, dtype=np.float64))
    return (np.stack(kmers).astype(np.float32), np.stack(depth), np.stack(flen), scale)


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


def _train_ntxent(whole, trains, halves, params: EncoderParams, threads: int,
                  checkpoint: Path | None = None, own: int | None = None, frags=None):  # fmt: skip
    """In-batch contrastive training (NT-Xent, the module docstring); embed every row.

    `halves` holds both halves of every training contig, in training order. `own` is the
    training sample's depth column (for `augment`). `frags` is `_fragments`' bank (with
    `params.fragments`). Checkpoints and resumes as `_train_and_embed`, every
    `max(1, epochs // 20)` epochs and after the last.
    """
    import torch
    import torch.nn.functional as F

    previous = torch.get_num_threads()
    torch.set_num_threads(max(1, threads))
    try:
        t0 = time.perf_counter()
        torch.manual_seed(params.seed)
        rng = np.random.default_rng(params.seed)
        train = whole[trains]
        n = len(train)
        if len(halves) != 2 * n:
            raise ValueError("encoder: ntxent needs both halves of every training contig")
        views = np.stack([train, halves[0::2], halves[1::2]])  # whole, first half, second half
        n_depth = whole.shape[1] - 136
        if params.fragments:
            if frags is None or frags[0].shape[:2] != (params.fragments, n):
                raise ValueError("encoder: fragments need the bank of every training contig")
            fk, fdepth, flen, fscale = frags
            fviews = np.concatenate([fk, np.zeros((params.fragments, n, n_depth), np.float32)], 2)
            views = np.concatenate([views, fviews])
        batch = min(params.batch_size, n)
        model = _model(whole.shape[1])
        opt = torch.optim.AdamW(model.parameters(), lr=params.learning_rate, weight_decay=1e-4)
        warm, epochs = NTXENT_WARMUP, params.epochs

        def factor(e):
            if e < warm:
                return 1.0
            return 0.5 * (1 + np.cos(np.pi * (e - warm) / max(1, epochs - warm)))

        sched = torch.optim.lr_scheduler.LambdaLR(opt, factor)
        every = max(1, epochs // 20)
        steps, first_epoch, earlier = 0, 0, 0.0
        if checkpoint is not None and checkpoint.exists():
            state = torch.load(checkpoint, weights_only=False)
            model.load_state_dict(state["model"])
            opt.load_state_dict(state["opt"])
            sched.load_state_dict(state["sched"])
            rng.bit_generator.state = state["rng"]
            torch.set_rng_state(state["torch_rng"])
            first_epoch, steps, earlier = state["epoch"] + 1, state["steps"], state["seconds"]
        target = torch.cat([torch.arange(batch, 2 * batch), torch.arange(batch)])
        self_mask = torch.eye(2 * batch, dtype=torch.bool)
        for epoch in range(first_epoch, epochs):
            if params.fragments:  # each fragment's depth, re-sampled at its length
                lam = fdepth * flen[..., None] / READ_LENGTH
                reads = rng.poisson(lam)
                views[3:, :, 136:] = (reads * READ_LENGTH / flen[..., None] + PSEUDO) / fscale
            order = rng.permutation(n)
            if params.fragments:  # a long view, and a half or a fragment that is not it
                va = rng.integers(0, 3, n)
                vb = rng.integers(1, len(views), n)
                vb = np.where(vb == va, np.where(va == 1, 2, 1), vb)
            else:
                pair = rng.integers(0, 3, n)  # (whole, first), (whole, second), (first, second)
                va = np.where(pair == 2, 1, 0)
                vb = np.where(pair == 0, 1, 2)
            model.train()
            for s in range(0, n - batch + 1, batch):
                idx = order[s : s + batch]
                xa = views[va[idx], idx]
                xb = views[vb[idx], idx]
                if params.augment:
                    dep = xb[:, 136:]
                    lower = np.exp(-np.abs(rng.normal(0, 0.5, dep.shape)))
                    f = np.where(rng.random(dep.shape) < 0.5, lower, 1.0)
                    if own is not None:
                        f[:, own] = np.exp(rng.normal(0, 0.1, len(dep)))
                    xb = np.concatenate([xb[:, :136], dep * f], axis=1).astype(np.float32)
                z = F.normalize(model(torch.from_numpy(np.concatenate([xa, xb]))), dim=1)
                sim = (z @ z.T / params.temperature).masked_fill(self_mask, float("-inf"))
                loss = F.cross_entropy(sim, target)
                opt.zero_grad()
                loss.backward()
                opt.step()
                steps += 1
            sched.step()
            if checkpoint is not None and ((epoch + 1) % every == 0 or epoch + 1 == epochs):
                tmp = checkpoint.with_suffix(".tmp")
                torch.save({"model": model.state_dict(), "opt": opt.state_dict(),
                            "sched": sched.state_dict(), "rng": rng.bit_generator.state,
                            "torch_rng": torch.get_rng_state(), "epoch": epoch, "steps": steps,
                            "seconds": earlier + time.perf_counter() - t0}, tmp)  # fmt: skip
                os.replace(tmp, checkpoint)
        t1 = time.perf_counter()
        model.eval()
        with torch.no_grad():
            emb = F.normalize(model(torch.from_numpy(whole)), dim=1).numpy().astype(np.float32)
    finally:
        torch.set_num_threads(previous)
    if not np.all(np.isfinite(emb)):
        raise ValueError("encoder: non-finite embedding")
    info = {
        "loss": "ntxent", "batch_contigs": int(batch), "depth_columns": int(n_depth),
        "steps": steps, "train_seconds": round(earlier + t1 - t0, 1),
        "resumed_at_epoch": first_epoch,
    }  # fmt: skip
    return emb, info


def training_key(whole, trains, halves, params: EncoderParams, threads: int) -> str:
    """SHA-256 of a training's inputs, settings, thread count and PyTorch version.

    Settings added later (`ADDED_DEFAULTS`) are left out at their defaults, so trainings
    cached before they existed keep their keys.
    """
    import torch

    settings = {
        k: v
        for k, v in params.__dict__.items()
        if k not in ADDED_DEFAULTS or v != ADDED_DEFAULTS[k]
    }
    settings.pop("members", None)  # a training is one member; its seed tells it apart
    h = hashlib.sha256()
    for a in (whole, trains, halves):
        a = np.ascontiguousarray(a)
        h.update(str((a.dtype.str, a.shape)).encode())
        h.update(a.tobytes())
    h.update(json.dumps([settings, threads, torch.__version__], sort_keys=True).encode())
    return h.hexdigest()


def _task(seqs, h1, h2, params: EncoderParams, threads: int, cache_dir=None, own=None):
    t0 = time.perf_counter()
    whole, trains, halves, info = _inputs(seqs, h1, h2, params)
    info["inputs_seconds"] = round(time.perf_counter() - t0, 1)
    info["seed"] = params.seed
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
    if params.loss == "ntxent":
        frags = _fragments(seqs, h1, h2, params) if params.fragments else None
        emb, train_info = _train_ntxent(whole, trains, halves, params, threads, checkpoint, own,
                                        frags)  # fmt: skip
    else:
        emb, train_info = _train_and_embed(whole, trains, halves, params, threads, checkpoint)
    if done is not None:
        tmp = done.with_suffix(".tmp.npz")
        np.savez(tmp, x=emb, info=json.dumps(train_info))
        os.replace(tmp, done)
        checkpoint.unlink(missing_ok=True)
        train_info["cache"] = "miss"
    return emb, info | train_info


def embed(seqs, h1, h2, samples, sample_names, params: EncoderParams, threads: int = 1,
          cache_dir=None, depth_names=None):  # fmt: skip
    """The embedding of every contig (n x 100 x members, float32) and per-training statistics.

    `samples` is each contig's sample index into `sample_names`; with `params.joint` one
    model is trained on all contigs, otherwise one per sample. `depth_names` names the
    split depth's columns (needed with `augment`, to find each sample's own column). With
    `cache_dir`, finished trainings are reused and unfinished ones resume (see the module
    docstring).
    """
    from dataclasses import replace

    samples = np.asarray(samples)
    if params.joint:
        groups = [("all", np.arange(len(seqs)))]
    else:
        groups = [(sample_names[s], np.flatnonzero(samples == s)) for s in range(len(sample_names))]
        groups = [(name, idx) for name, idx in groups if len(idx)]
    owns = {}
    for name, _ in groups:
        owns[name] = None
        if params.augment:
            if depth_names is None or name not in depth_names:
                raise ValueError(f"encoder: augment needs sample {name!r}'s own depth column")
            owns[name] = list(depth_names).index(name)
    jobs = [(name, idx, m) for name, idx in groups for m in range(params.members)]
    workers = max(1, min(len(jobs), threads))
    per = max(1, threads // workers)
    tasks = [([seqs[i] for i in idx], h1[idx], h2[idx], replace(params, seed=params.seed + m),
              per, cache_dir, owns[name]) for name, idx, m in jobs]  # fmt: skip
    if workers == 1:
        results = [_task(*t) for t in tasks]
    else:
        with ProcessPoolExecutor(workers, mp_context=get_context("spawn")) as pool:
            results = list(pool.map(_task, *zip(*tasks, strict=True)))
    x = np.zeros((len(seqs), EMBEDDING_DIM * params.members), dtype=np.float32)
    stats = {"trainings": {}, "workers": workers, "threads_per_training": per,
             "members": params.members}  # fmt: skip
    for (name, idx, m), (emb, info) in zip(jobs, results, strict=True):
        x[idx, m * EMBEDDING_DIM : (m + 1) * EMBEDDING_DIM] = emb
        stats["trainings"][name if params.members == 1 else f"{name}/m{m}"] = info
    return x, stats
