"""E076 iteration 7: short-fragment views for the encoder, probed on one cohort sample.

The contigs that would complete the cohort's incomplete bins are mostly 1-2.5 kb (52% of the
bp), and those contigs have the poorest neighbourhoods in the default's embedding (kNN
same-species share 0.55 at 1-1.5 kb against 0.88 at >= 10 kb). The default's in-batch
encoder (binner.encoder, `ntxent`) trains on contigs of at least 2.5 kb with three views: the
whole contig and its two halves. Here each training contig also gets `FRAGS` fragment views
of 1,000 bp to min(2,500, length / 2) bp (log-uniform length, uniform start; 4-mers from the
fragment), whose depth is the containing half's, re-sampled every epoch at the fragment's
length (reads ~ Poisson(depth x length / 150), as the learned recruiter's fragments). Each
epoch a contig's pair is one long view (whole or a half) and one other view (a half or a
fragment), the second with E071's depth augmentation, as the default.

Arms (same seed, same epochs, same everything else): `base` (the default's views) and
`frags`. Measured on the sample's contigs of at least 1 kb: the kNN (20, cosine) same-species
share by length band (Metabuli labels, scoring only), and the embedding is saved for binning.

Usage: python enc76.py SAMPLE ARM [EPOCHS] [THREADS] [SEED]
"""

from __future__ import annotations

import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
from binner.encoder import PSEUDO, _model  # noqa: E402
from binner.features.composition import kmer_frequencies  # noqa: E402

DATA = ROOT / "data" / "prjna820119-megahit-s3"
OUT = ROOT / "scratch" / "e076" / "enc"
FRAGS = 4
MIN_LEN = 1000
TRAIN_MIN = 2500
BANDS = (1000, 1500, 2500, 5000, 10000, 10**9)


def load(sample: str):
    ids, seqs, name, buf = [], [], None, []
    with gzip.open(DATA / "contigs.fna.gz", "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name is not None and name.startswith(sample + "C") and sum(map(len, buf)) >= MIN_LEN:
                    ids.append(name)
                    seqs.append("".join(buf))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None and name.startswith(sample + "C") and sum(map(len, buf)) >= MIN_LEN:
        ids.append(name)
        seqs.append("".join(buf))
    pos = {c: i for i, c in enumerate(ids)}
    h1 = h2 = None
    with gzip.open(DATA / "halves.tsv.gz", "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")[1:]
        cols = sorted({h[:-3] for h in head}, key=lambda s: head.index(s + "_h1"))
        j1 = [head.index(c + "_h1") for c in cols]
        j2 = [head.index(c + "_h2") for c in cols]
        h1 = np.zeros((len(ids), len(cols)))
        h2 = np.zeros((len(ids), len(cols)))
        for line in fh:
            f = line.rstrip("\n").split("\t")
            r = pos.get(f[0])
            if r is not None:
                v = np.array(f[1:], dtype=float)
                h1[r], h2[r] = v[j1], v[j2]
    return ids, seqs, h1, h2, cols


def main(sample: str, arm: str, epochs: int, threads: int, seed: int = 0) -> None:
    import torch
    import torch.nn.functional as F

    OUT.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(threads)
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    ids, seqs, h1, h2, cols = load(sample)
    own = cols.index(sample)
    lengths = np.array([len(s) for s in seqs])
    h1, h2 = h1 + PSEUDO, h2 + PSEUDO
    trains = lengths >= TRAIN_MIN
    scale = np.ceil(np.vstack([h1[trains], h2[trains]]).mean(axis=0) / 100) * 100
    whole = np.hstack([kmer_frequencies(seqs, 4, PSEUDO), (h1 + h2) / 2 / scale]).astype(np.float32)
    tidx = np.flatnonzero(trains)
    hs, hd = [], []
    for i in tidx:
        cut = len(seqs[i]) // 2
        hs += [seqs[i][:cut], seqs[i][cut:]]
    halves = kmer_frequencies(hs, 4, PSEUDO)
    views = [whole[tidx],
             np.hstack([halves[0::2], h1[tidx] / scale]).astype(np.float32),
             np.hstack([halves[1::2], h2[tidx] / scale]).astype(np.float32)]  # fmt: skip
    frag_raw, frag_len = [], []
    if arm == "frags":
        for _ in range(FRAGS):
            fs, fd, fl = [], [], []
            for i in tidx:
                L = len(seqs[i])
                hi = min(2500, L // 2)
                fl_ = int(np.exp(rng.uniform(np.log(1000), np.log(hi))))
                st = int(rng.integers(0, L - fl_ + 1))
                fs.append(seqs[i][st : st + fl_])
                fd.append(h1[i] if st + fl_ // 2 < L // 2 else h2[i])
                fl.append(fl_)
            views.append(np.hstack([kmer_frequencies(fs, 4, PSEUDO), np.zeros((len(fs), len(cols)))]).astype(np.float32))
            frag_raw.append(np.array(fd))
            frag_len.append(np.array(fl, dtype=float))
    V = np.stack(views)
    n = len(tidx)
    print(f"{sample} {arm}: {len(ids)} contigs, {n} training, {V.shape[0]} views, prep {time.time() - t0:.0f} s", flush=True)
    batch = min(1024, n)
    model = _model(whole.shape[1])
    opt = torch.optim.AdamW(model.parameters(), lr=1e-3, weight_decay=1e-4)
    warm = 10
    sched = torch.optim.lr_scheduler.LambdaLR(
        opt, lambda e: 1.0 if e < warm else 0.5 * (1 + np.cos(np.pi * (e - warm) / max(1, epochs - warm))))
    target = torch.cat([torch.arange(batch, 2 * batch), torch.arange(batch)])
    self_mask = torch.eye(2 * batch, dtype=torch.bool)
    t1 = time.time()
    for epoch in range(epochs):
        if arm == "frags":  # re-sample the fragments' depth at their length
            for k in range(FRAGS):
                lam = frag_raw[k] * frag_len[k][:, None] / 150
                V[3 + k, :, 136:] = (rng.poisson(lam) * 150 / frag_len[k][:, None] + PSEUDO) / scale
        order = rng.permutation(n)
        va = rng.integers(0, 3, n)  # a long view: whole, first or second half
        if arm == "frags":
            vb = rng.integers(1, V.shape[0], n)  # a half or a fragment, not the same view
            vb = np.where(vb == va, np.where(va == 1, 2, 1), vb)
        else:
            vb = np.where(va == 0, rng.integers(1, 3, n), np.where(va == 1, 2, 0))
        model.train()
        for s in range(0, n - batch + 1, batch):
            idx = order[s : s + batch]
            xa = V[va[idx], idx]
            xb = V[vb[idx], idx].copy()
            dep = xb[:, 136:]
            lower = np.exp(-np.abs(rng.normal(0, 0.5, dep.shape)))
            fct = np.where(rng.random(dep.shape) < 0.5, lower, 1.0)
            fct[:, own] = np.exp(rng.normal(0, 0.1, len(dep)))
            xb[:, 136:] = dep * fct
            z = F.normalize(model(torch.from_numpy(np.concatenate([xa, xb]))), dim=1)
            sim = (z @ z.T / 0.1).masked_fill(self_mask, float("-inf"))
            loss = F.cross_entropy(sim, target)
            opt.zero_grad()
            loss.backward()
            opt.step()
        sched.step()
        if (epoch + 1) % 50 == 0:
            print(f"epoch {epoch + 1}: loss {loss.item():.3f}, {time.time() - t1:.0f} s", flush=True)
    model.eval()
    with torch.no_grad():
        emb = F.normalize(model(torch.from_numpy(whole)), dim=1).numpy()
    tag = "" if seed == 0 else f"-s{seed}"
    np.savez(OUT / f"emb-{sample}-{arm}-e{epochs}{tag}.npz", ids=np.array(ids), x=emb)
    # kNN same-species share by length band
    sp = {}
    with gzip.open(ROOT / "scratch/e070/tax/metabuli-gtdb226-taxa.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0].startswith(sample + "C") and f[3]:
                sp[f[0]] = f[3]
    names = {}
    lab = np.array([names.setdefault(sp[c], len(names)) if c in sp else -1 for c in ids])
    nn = np.zeros((len(ids), 20), dtype=np.int64)
    for a in range(0, len(ids), 4096):
        sim = emb[a : a + 4096] @ emb.T
        sim[np.arange(sim.shape[0]), a + np.arange(sim.shape[0])] = -np.inf
        nn[a : a + 4096] = np.argpartition(-sim, 20, axis=1)[:, :20]
    res = {"sample": sample, "arm": arm, "epochs": epochs, "seed": seed,
           "train_seconds": round(time.time() - t1)}
    for lo, hi in zip(BANDS[:-1], BANDS[1:], strict=True):
        s = np.flatnonzero((lab >= 0) & (lengths >= lo) & (lengths < hi))
        ok = lab[nn[s]] >= 0
        res[f"{lo}-{hi}"] = round(float(((lab[nn[s]] == lab[s][:, None]) & ok).sum() / ok.sum()), 4)
    print(json.dumps(res), flush=True)
    with open(HERE / "enc76.jsonl", "a") as fh:
        fh.write(json.dumps(res) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 200,
         int(sys.argv[4]) if len(sys.argv) > 4 else 3, int(sys.argv[5]) if len(sys.argv) > 5 else 0)
