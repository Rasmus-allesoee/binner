"""E067: does a self-supervised contrastive encoder place real contigs better than v0's features?

The probe behind the deep-learning candidate. On a few samples of a real-assembly site, for
contigs of at least 1 kb (v0's graph floor):
- `raw`: v0's own feature space (`binner.pipeline.v0_features`: log TNF and log(1 + depth),
  z-scored, block-scaled, depth weight 4), Euclidean;
- `tnf`, `depth`: each block alone;
- `learned`: a COMEBin-style contrastive encoder, trained here without labels. Each contig
  gives `VIEWS` random fragments (50-100% of its length, at least 500 bp) whose TNF is
  recomputed, with log-normal noise on depth; an MLP on v0's scaled features is trained with
  NT-Xent so that views of one contig embed together. Embeddings are compared by cosine.
  Starting from v0's features, it can only win by learning what fragments of one contig share.
Scored with truth: for every labelled contig, the share of its 10 nearest labelled neighbours
in its own sample (as v0 builds one graph per sample) that are its genome, by contig length.

Usage: python rep67.py CONTIGS DEPTH TRUTH SAMPLES(S6,S16,...) OUT_JSON [--epochs 40]
"""

from __future__ import annotations

import argparse
import gzip
import json
import time
from pathlib import Path

import numpy as np
import torch
from sklearn.neighbors import NearestNeighbors
from torch import nn

from binner.features.composition import kmer_frequencies
from binner.pipeline import Config, v0_features

VIEWS = 4
LENGTHS = ((1000, 2500), (2500, 5000), (5000, 10**9))


def read(contigs: str, samples: set[str], sep: str = "C") -> dict[str, str]:
    out, name, parts = {}, None, []
    with gzip.open(contigs, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name and sum(map(len, parts)) >= 1000:
                    out[name] = "".join(parts)
                name = line[1:].split()[0]
                name = name if name.split(sep, 1)[0] in samples else None
                parts = []
            elif name:
                parts.append(line.strip())
    if name and sum(map(len, parts)) >= 1000:
        out[name] = "".join(parts)
    return out


def scale(tnf_freq, depth, mu_t, sd_t, mu_d, sd_d, w):
    t = (np.log(tnf_freq) - mu_t) / sd_t
    d = (np.log1p(depth) - mu_d) / sd_d
    return np.hstack([t / np.sqrt(t.shape[1]), w * d / np.sqrt(d.shape[1])]).astype(np.float32)


class Encoder(nn.Module):
    def __init__(self, n_in: int, n_out: int = 128):
        super().__init__()
        self.body = nn.Sequential(nn.Linear(n_in, 512), nn.BatchNorm1d(512), nn.LeakyReLU(),
                                  nn.Linear(512, 512), nn.BatchNorm1d(512), nn.LeakyReLU(),
                                  nn.Linear(512, n_out))  # fmt: skip
        self.head = nn.Sequential(nn.LeakyReLU(), nn.Linear(n_out, 128))

    def forward(self, x):
        h = self.body(x)
        return h, self.head(h)


def nt_xent(z: torch.Tensor, n: int, tau: float) -> torch.Tensor:
    z = nn.functional.normalize(z, dim=1)
    sim = z @ z.T / tau
    sim.fill_diagonal_(-1e9)
    views = z.shape[0] // n
    target = torch.arange(z.shape[0]) % n
    pos = target[:, None] == target[None, :]
    pos.fill_diagonal_(False)
    log_prob = sim - torch.logsumexp(sim, dim=1, keepdim=True)
    return -(log_prob[pos].view(z.shape[0], views - 1)).mean()


def knn_score(x, genome, sample, length, metric) -> dict:
    out = {f"{lo}-{hi}": [] for lo, hi in LENGTHS}
    out["all"] = []
    for s in np.unique(sample):
        m = (sample == s) & (genome >= 0)
        xs, gs, ls = x[m], genome[m], length[m]
        nn_ = NearestNeighbors(n_neighbors=11, metric=metric).fit(xs)
        _, idx = nn_.kneighbors(xs)
        same = (gs[idx[:, 1:]] == gs[:, None]).mean(axis=1)
        out["all"] += same.tolist()
        for lo, hi in LENGTHS:
            out[f"{lo}-{hi}"] += same[(ls >= lo) & (ls < hi)].tolist()
    return {k: round(float(np.mean(v)), 4) for k, v in out.items() if v}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("contigs")
    ap.add_argument("depth")
    ap.add_argument("truth")
    ap.add_argument("samples")
    ap.add_argument("out")
    ap.add_argument("--epochs", type=int, default=40)
    ap.add_argument("--tau", type=float, default=0.1)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    torch.manual_seed(a.seed)
    samples = set(a.samples.split(","))
    t0 = time.time()
    seqs = read(a.contigs, samples)
    names = list(seqs)
    where = {c: i for i, c in enumerate(names)}
    depth = np.zeros((len(names), 0))
    with gzip.open(a.depth, "rt") as fh:
        cols = fh.readline().rstrip("\n").split("\t")[1:]
        depth = np.zeros((len(names), len(cols)), dtype=np.float64)
        for line in fh:
            c, rest = line.split("\t", 1)
            i = where.get(c)
            if i is not None:
                depth[i] = np.array(rest.split(), dtype=float)
    gmap, genome = {}, np.full(len(names), -1)
    with open(a.truth) as fh:
        fh.readline()
        for line in fh:
            c, g, _ = line.rstrip("\n").split("\t")
            i = where.get(c)
            if i is not None and g:
                genome[i] = gmap.setdefault(g, len(gmap))
    sample = np.array([c.split("C", 1)[0] for c in names])
    length = np.array([len(seqs[c]) for c in names])
    report = {"samples": sorted(samples), "contigs": len(names),
              "labelled": int((genome >= 0).sum()), "read_seconds": round(time.time() - t0, 1)}  # fmt: skip
    print(json.dumps(report), flush=True)

    config = Config()
    raw = v0_features([seqs[c] for c in names], depth, config)
    freq = kmer_frequencies([seqs[c] for c in names], config.kmer_k, config.kmer_pseudocount)
    lt, ld = np.log(freq), np.log1p(depth)
    mu_t, sd_t = lt.mean(0), lt.std(0) + 1e-9
    mu_d, sd_d = ld.mean(0), ld.std(0) + 1e-9
    n_t = freq.shape[1]
    scores = {"raw": knn_score(raw, genome, sample, length, "euclidean"),
              "tnf": knn_score(raw[:, :n_t], genome, sample, length, "euclidean"),
              "depth": knn_score(raw[:, n_t:], genome, sample, length, "euclidean")}  # fmt: skip
    print(json.dumps(scores), flush=True)

    # views: random fragments with recomputed TNF, noisy depth
    t1 = time.time()
    views = np.zeros((VIEWS, len(names), raw.shape[1]), dtype=np.float32)
    for v in range(VIEWS):
        frags = []
        for c in names:
            s = seqs[c]
            n = len(s)
            m = int(max(500, rng.uniform(0.5, 1.0) * n))
            st = int(rng.integers(0, n - m + 1))
            frags.append(s[st:st + m])
        f = kmer_frequencies(frags, config.kmer_k, config.kmer_pseudocount)
        noisy = depth * np.exp(rng.normal(0, 0.15, depth.shape))
        views[v] = scale(f, noisy, mu_t, sd_t, mu_d, sd_d, config.depth_weight)
    report["view_seconds"] = round(time.time() - t1, 1)

    model = Encoder(raw.shape[1])
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-4)
    batch = 1024
    xv = torch.from_numpy(views)
    losses = []
    t2 = time.time()
    for epoch in range(a.epochs):
        order = rng.permutation(len(names))
        total = 0.0
        for k in range(0, len(order) - batch + 1, batch):
            idx = torch.from_numpy(order[k:k + batch])
            x = xv[:, idx].reshape(-1, raw.shape[1])
            _, z = model(x)
            loss = nt_xent(z, batch, a.tau)
            opt.zero_grad()
            loss.backward()
            opt.step()
            total += float(loss)
        losses.append(round(total / max(1, len(order) // batch), 4))
    report["train_seconds"] = round(time.time() - t2, 1)
    report["loss_first_last"] = [losses[0], losses[-1]]
    model.eval()
    with torch.no_grad():
        emb = model(torch.from_numpy(raw))[0].numpy()
    scores["learned"] = knn_score(emb, genome, sample, length, "cosine")
    with torch.no_grad():
        both = np.hstack([raw, 0.5 * emb / np.linalg.norm(emb, axis=1, keepdims=True)])
    scores["raw+learned"] = knn_score(both, genome, sample, length, "euclidean")
    report["scores"] = scores
    print(json.dumps(report, indent=1), flush=True)
    Path(a.out).write_text(json.dumps(report, indent=1) + "\n")


if __name__ == "__main__":
    main()
