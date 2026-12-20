"""E071: our own self-supervised contig encoder (prototype, PyTorch, the `ml` environment).

Usage: python enc71.py CONTIGS SPLIT_DEPTH_DIR OUT_NPZ --variant rep|aug [--floor N]
       [--samples S1,S2] [--epochs 15] [--threads T] [--seed 0]

Per sample, an MLP (inputs -> 512 -> 512 -> 100; batch norm, leaky ReLU, dropout 0.2) is
trained as SemiBin2 2.6.1 trains its multi-sample model (`self_supervised_model.train_self`,
read from its source): inputs are a contig's 136 canonical 4-mer frequencies (counts + 1e-5,
normalized) and its abundance in every sample (the mean of its two halves' `strobealign
--aemb` abundance, + 1e-5); must-links are the two halves of each contig of at least
SemiBin2's must-link threshold (the length below which 2% of the binned bp lies, at least
4,000 bp), each half with its own 4-mers and abundance; cannot-links are random pairs of
contigs, min(500 x halves, 4 million) per epoch, drawn anew each epoch; the loss is
SemiBin2's (squared distance for must-links, squared hinge at distance 1 for cannot-links);
Adam (1e-3), learning rate times 0.9 per epoch, batches of 2048, 15 epochs. With five or more
samples SemiBin2 may normalize abundance (`norm_abundance`); on the probe's samples it did not
(emb71.py's log), so neither does this.

Variants:
- rep: SemiBin2's recipe as above.
- aug: rep plus one augmentation from E071's diagnosis. In each must-link pair, the second
  half's abundance in the *other* samples is lowered, each column with probability 0.5 by a
  factor exp(-|N(0, 0.5)|) (median 0.71), and its own-sample abundance jittered by
  exp(N(0, 0.1)). In a cohort of different people, the parts of a genome that the person's own
  strain carries and the others' do not are lower in the other samples; the model should treat
  that as within-genome variation.

Every contig of the sample of at least --floor bp (default 1,000) is embedded by the trained
model in evaluation mode. Writes `ids` and `x` (float32, 100 columns) for v0's `features: file`
(`binbench run --features`), and OUT_NPZ.json with per-sample counts and training seconds.
"""

from __future__ import annotations

import argparse
import gzip
import json
import time
from pathlib import Path

import numpy as np
import torch
from torch import nn

from binner.features.composition import kmer_frequencies
from binner.io import read_fasta

SEP = "C"
PSEUDO = 1e-5


class Encoder(nn.Module):
    """SemiBin2's `Semi_encoding_multiple` encoder: inputs -> 512 -> 512 -> 100."""

    def __init__(self, n: int):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(n, 512), nn.BatchNorm1d(512), nn.LeakyReLU(), nn.Dropout(0.2),
            nn.Linear(512, 512), nn.BatchNorm1d(512), nn.LeakyReLU(), nn.Dropout(0.2),
            nn.Linear(512, 100),
        )  # fmt: skip

    def forward(self, x):
        return self.net(x)


def must_link_threshold(lengths: np.ndarray) -> int:
    """SemiBin2's `get_must_link_threshold`: 2% of the binned bp lies below it, at least 4 kb."""
    x = np.sort(lengths)
    frac = np.cumsum(x) / x.sum()
    return int(max(4000, x[np.argmax(frac > 0.02)]))


def read_split(split_dir: Path, prefix: str, columns: list[str]) -> dict[str, np.ndarray]:
    """Half -> abundance per sample file (column order `columns`), for one sample's contigs."""
    out: dict[str, np.ndarray] = {}
    for j, name in enumerate(columns):
        with gzip.open(split_dir / f"{name}.tsv.gz", "rt") as fh:
            for line in fh:
                if not line.startswith(prefix):
                    continue
                half, value = line.rstrip("\n").split("\t")[:2]
                row = out.get(half)
                if row is None:
                    row = out[half] = np.zeros(len(columns))
                row[j] = float(value)
    return out


def loss_fn(e1, e2, label):
    d = torch.norm(e1 - e2, p=2, dim=1)
    return torch.mean(label * d.square() + (1 - label) * torch.relu(1 - d).square())


def train(whole: np.ndarray, halves: np.ndarray, own: int, variant: str, epochs: int,
          rng: np.random.Generator, max_cannot: int = 4_000_000) -> Encoder:  # fmt: skip
    n_feat = whole.shape[1]
    model = Encoder(n_feat)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3)
    sched = torch.optim.lr_scheduler.StepLR(opt, step_size=1, gamma=0.9)
    n = len(whole)
    n_cannot = min(len(halves) * 1000 // 2, max_cannot)
    first, second = halves[0::2], halves[1::2].copy()
    n_depth = n_feat - 136
    for _ in range(epochs):
        i1 = rng.integers(0, n, n_cannot)
        i2 = (i1 + 1 + rng.integers(0, n - 1, n_cannot)) % n
        b2 = second
        if variant == "aug":
            b2 = second.copy()
            dep = b2[:, 136:]
            factor = np.exp(-np.abs(rng.normal(0, 0.5, dep.shape)))
            factor = np.where(rng.random(dep.shape) < 0.5, factor, 1.0)
            factor[:, own] = np.exp(rng.normal(0, 0.1, len(dep)))
            b2[:, 136:] = dep * factor
            assert n_depth == dep.shape[1]
        x1 = np.concatenate([whole[i1], first]).astype(np.float32)
        x2 = np.concatenate([whole[i2], b2]).astype(np.float32)
        y = np.zeros(len(x1), dtype=np.float32)
        y[n_cannot:] = 1.0
        order = rng.permutation(len(x1))
        model.train()
        for s in range(0, len(order) - 2047, 2048):  # drop_last, as SemiBin2
            idx = order[s : s + 2048]
            e1 = model(torch.from_numpy(x1[idx]))  # each view on its own, as SemiBin2's forward
            e2 = model(torch.from_numpy(x2[idx]))
            loss = loss_fn(e1.double(), e2.double(), torch.from_numpy(y[idx]).double())
            opt.zero_grad()
            loss.backward()
            opt.step()
        sched.step()
    return model


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("contigs")
    p.add_argument("split_dir")
    p.add_argument("out")
    p.add_argument("--variant", choices=("rep", "aug"), required=True)
    p.add_argument("--floor", type=int, default=1000)
    p.add_argument("--train-floor", type=int, default=2500,
                   help="contigs that train the model and its cannot-links (SemiBin2's rule "
                   "chose 2,500 on this cohort)")  # fmt: skip
    p.add_argument("--samples")
    p.add_argument("--epochs", type=int, default=15)
    p.add_argument("--cannot", type=int, default=4_000_000,
                   help="most cannot-link pairs per epoch (SemiBin2: 4 million; lower for tests)")
    p.add_argument("--threads", type=int, default=0)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--dump-features", help="write each sample's training inputs to PREFIX-S.npz")
    a = p.parse_args()
    if a.threads:
        torch.set_num_threads(a.threads)
    torch.manual_seed(a.seed)
    rng = np.random.default_rng(a.seed)
    split_dir = Path(a.split_dir)
    columns = sorted(f.name[: -len(".tsv.gz")] for f in split_dir.glob("*.tsv.gz"))
    by_sample: dict[str, list[tuple[str, str]]] = {}
    for name, seq in read_fasta(a.contigs):
        if len(seq) >= min(a.floor, a.train_floor):
            by_sample.setdefault(name.split(SEP, 1)[0], []).append((name, seq))
    samples = a.samples.split(",") if a.samples else sorted(by_sample)
    ids, blocks, report = [], [], {"variant": a.variant, "columns": columns, "samples": {}}
    for s in samples:
        t0 = time.perf_counter()
        contigs = by_sample[s]
        split = read_split(split_dir, f"{s}{SEP}", columns)
        names = [c for c, _ in contigs]
        seqs = [x for _, x in contigs]
        lengths = np.array([len(x) for x in seqs])
        # SemiBin2's abundance route (generate_cov_from_abundances, utils.split_data): halves
        # + 1e-5, each column divided by ceil(mean / 100) x 100 over the halves of the
        # sample's binned contigs; a whole contig is the mean of its two scaled halves.
        h1 = np.stack([split[f"{c}_1"] for c in names]) + PSEUDO
        h2 = np.stack([split[f"{c}_2"] for c in names]) + PSEUDO
        binned = lengths >= a.train_floor
        scale = np.ceil(np.vstack([h1[binned], h2[binned]]).mean(axis=0) / 100) * 100
        h1, h2 = h1 / scale, h2 / scale
        depth = (h1 + h2) / 2
        whole = np.hstack([kmer_frequencies(seqs, 4, PSEUDO), depth]).astype(np.float32)
        trains = lengths >= a.train_floor
        threshold = must_link_threshold(lengths[trains])
        long_ = np.flatnonzero(trains & (lengths >= threshold))
        half_seqs, half_depth = [], []
        for i in long_:
            h = len(seqs[i]) // 2
            half_seqs += [seqs[i][:h], seqs[i][h:]]
            half_depth += [h1[i], h2[i]]
        halves = np.hstack(
            [kmer_frequencies(half_seqs, 4, PSEUDO), np.stack(half_depth)]
        ).astype(np.float32)
        own = columns.index(s)
        if a.dump_features:  # inputs of the contigs SemiBin2 bins, to check against its model
            np.savez(f"{a.dump_features}-{s}.npz", ids=np.array(names)[trains], x=whole[trains])
        t1 = time.perf_counter()
        model = train(whole[trains], halves, own, a.variant, a.epochs, rng, a.cannot)
        t2 = time.perf_counter()
        keep = lengths >= a.floor
        model.eval()
        with torch.no_grad():
            emb = model(torch.from_numpy(whole[keep])).numpy()
        ids += [c for c, k in zip(names, keep, strict=True) if k]
        blocks.append(emb.astype(np.float32))
        report["samples"][s] = {
            "contigs_embedded": int(keep.sum()), "contigs_training": int(trains.sum()),
            "must_link_threshold": threshold, "must_link_pairs": int(len(long_)),
            "abundance_scale": scale.tolist(),
            "features_seconds": round(t1 - t0, 1), "train_seconds": round(t2 - t1, 1),
        }  # fmt: skip
        print(s, json.dumps(report["samples"][s]), flush=True)
    x = np.vstack(blocks)
    if not np.all(np.isfinite(x)):
        raise SystemExit("non-finite embedding values")
    np.savez(a.out, ids=np.array(ids), x=x)
    Path(a.out + ".json").write_text(json.dumps(report, indent=1) + "\n")
    print(f"wrote {a.out}: {x.shape}", flush=True)


if __name__ == "__main__":
    main()
