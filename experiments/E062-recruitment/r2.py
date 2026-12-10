"""E062 R2: the learned recruiter, the deep-learning arm (truth only to score).

A per-site network classifies a contig into one of the likelihood recruiter's components
(the sample's selected bins and background components; logits of other samples' components
are masked, so it is one classifier per sample sharing weights). No truth: the labels are
v0's own bins and pool candidates (pseudo-labels).

- Inputs: log 4-mer frequencies (pseudocount 1), log(depth + 0.05) for all 20 columns,
  each z-scored with the eligible contigs' statistics, and log length.
- Views (CompleteBin's dynamic multi-view idea, here as augmentation): every epoch sees
  each member contig once and each of its two banked sub-fragments (500-2,500 bp, 4-mers
  from the sequence) with depth freshly simulated from the parent by the likelihood
  recruiter's noise model (`fragments.simulate`, a new seed per epoch).
- Network: 157 -> 384 -> 384 -> components, LayerNorm and GELU, dropout 0.1; AdamW, cosine
  learning rate, label smoothing 0.05, 5 epochs, batch 1,024.
- Rejection, calibrated as R1's: four models, each trained without a quarter of the
  selected bins, score the held-out bins' members and fragments. Whatever lands on another
  selected bin with probability p is a false accept at p. Per length band, theta(alpha)
  is the smallest probability whose bp-weighted false-accept rate is at most alpha.
- Decision: an unbinned contig joins the argmax component if it is a selected bin, its
  probability is at least theta(band) and (eligible contigs) it adds no duplicated marker
  family.

With `--fusion`, the frozen fusion rule (`d0`, shape <= 0.5, JSD <= 0.002; the note's
operating point) runs first, as in the `src` recruiter, and R2 recruits into the fused
bins; the scores and judgements cover fusion and recruitment together.

Usage: .pixi/envs/ml/bin/python experiments/E062-recruitment/r2.py SITE [--fusion]
Output: arms-r2[-fusion]-<site>.json (NC and judgements per alpha, as `arms.py`).
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np
import torch
from torch import nn

import fragments as F
import recruit as R
from arms import ALPHAS, col_weight, judge, report
from common import HERE, best_bin, bin_majority, d51, load, score

EPOCHS = 5
HIDDEN = 384
FOLDS = 4
torch.set_num_threads(6)


class Net(nn.Module):
    def __init__(self, d_in: int, k: int):
        super().__init__()
        self.body = nn.Sequential(
            nn.Linear(d_in, HIDDEN), nn.LayerNorm(HIDDEN), nn.GELU(), nn.Dropout(0.1),
            nn.Linear(HIDDEN, HIDDEN), nn.LayerNorm(HIDDEN), nn.GELU(), nn.Dropout(0.1),
            nn.Linear(HIDDEN, k),
        )  # fmt: skip

    def forward(self, x):
        return self.body(x)


class Featurizer:
    def __init__(self, u):
        el = u.eligible
        self.t = self._tnf(u.kmer4[el])
        self.t_mu, self.t_sd = self.t.mean(0), self.t.std(0) + 1e-6
        d = np.log(u.depth[el].astype(np.float64) + 0.05)
        self.d_mu, self.d_sd = d.mean(0), d.std(0) + 1e-6
        del self.t

    @staticmethod
    def _tnf(k):
        c = k.astype(np.float64) + 1.0
        return np.log(c / c.sum(axis=1, keepdims=True))

    def __call__(self, kmer4, depth, length) -> np.ndarray:
        t = (self._tnf(kmer4) - self.t_mu) / self.t_sd
        d = (np.log(depth.astype(np.float64) + 0.05) - self.d_mu) / self.d_sd
        ln = (np.log(length.astype(np.float64)) - 8.0)[:, None]
        return np.hstack([t, d, ln]).astype(np.float32)


def train(x_real, y_real, s_real, bank_x_fn, y_frag, s_frag, mask, seed: int):
    """Train on real rows plus banked fragments (features re-drawn each epoch)."""
    torch.manual_seed(seed)
    k = mask.shape[1]
    net = Net(x_real.shape[1], k)
    opt = torch.optim.AdamW(net.parameters(), lr=2e-3, weight_decay=1e-4)
    n = len(y_real) + len(y_frag)
    steps = EPOCHS * ((n + 1023) // 1024)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=2e-3, total_steps=steps)
    loss_fn = nn.CrossEntropyLoss(label_smoothing=0.05)
    mask_t = torch.from_numpy(mask)
    rng = np.random.default_rng(seed)
    for epoch in range(EPOCHS):
        x = np.vstack([x_real, bank_x_fn(seed * 100 + epoch)])
        y = np.concatenate([y_real, y_frag])
        s = np.concatenate([s_real, s_frag])
        order = rng.permutation(len(y))
        net.train()
        total = 0.0
        for a in range(0, len(order), 1024):
            b = order[a:a + 1024]
            logits = net(torch.from_numpy(x[b]))
            logits = logits.masked_fill(~mask_t[torch.from_numpy(s[b])], -1e9)
            loss = loss_fn(logits, torch.from_numpy(y[b]))
            opt.zero_grad()
            loss.backward()
            opt.step()
            sched.step()
            total += float(loss) * len(b)
        print(f"    epoch {epoch}: loss {total / len(order):.3f}", flush=True)
    return net


@torch.no_grad()
def predict(net, x, s, mask):
    net.eval()
    best = np.zeros(len(x), dtype=np.int64)
    prob = np.zeros(len(x))
    mask_t = torch.from_numpy(mask)
    for a in range(0, len(x), 8192):
        logits = net(torch.from_numpy(x[a:a + 8192]))
        logits = logits.masked_fill(~mask_t[torch.from_numpy(s[a:a + 8192])], -1e9)
        p = torch.softmax(logits, dim=1)
        v, i = p.max(dim=1)
        best[a:a + 8192] = i.numpy()
        prob[a:a + 8192] = v.numpy()
    return best, prob


def threshold_for(prob, ok, bp, alpha) -> float:
    """Smallest theta with sum(bp[ok & prob >= theta]) / sum(bp) <= alpha."""
    return R._margin_for(prob, ok, bp, alpha)


def main(site: str, fusion: bool = False) -> None:
    t_start = time.perf_counter()
    u0 = load(site)
    base, _ = score(u0, u0.binning())
    major, _ = bin_majority(u0)
    has_bin = set(best_bin(u0))
    markers = d51.marker_counts(u0.run)
    fused = {}
    if fusion:
        comp0 = R.components(u0, markers)
        fused = R.fuse(u0, comp0, R.fusion_stats(u0, comp0, markers), 0.5, 10.0, 0.002, "d0")
    u = R.with_recruits(u0, fused) if fused else u0
    comp = R.components(u, markers)
    noise = R.fit_noise(u, comp, col_weight(u.depth.shape[1], None))
    k = len(comp.members)
    n_samples = int(u.sample.max()) + 1
    mask = np.zeros((n_samples, k), dtype=bool)
    mask[comp.sample, np.arange(k)] = True
    # Real rows: members of every component, labelled with the component.
    label = np.full(u.n, -1, dtype=np.int64)
    for j, m in enumerate(comp.members):
        label[m] = j
    real = np.flatnonzero(label >= 0)
    bank = F.build(u, rows=real, tag="-components")
    feat = Featurizer(u)
    x_real = feat(u.kmer4[real], u.depth[real], u.lengths[real])
    y_real, s_real = label[real], u.sample[real]
    y_frag, s_frag = label[bank["parent"]], u.sample[bank["parent"]]
    frag_band = R.band_of(bank["length"])

    def bank_x(seed, sel=None):
        dep = F.simulate(u, bank, noise, seed=seed)
        x = feat(bank["kmer4"], dep, bank["length"])
        return x if sel is None else x[sel]

    print(f"{site}: {k} components, {len(real)} member rows, {len(y_frag)} fragments", flush=True)
    # Calibration: models without a quarter of the selected bins.
    bins = np.flatnonzero(comp.is_bin)
    fold = np.random.default_rng(0).integers(0, FOLDS, len(bins))
    fa_p, fa_ok, fa_bp, fa_band = [], [], [], []
    for f in range(FOLDS):
        held = bins[fold == f]
        keep_c = np.ones(k, dtype=bool)
        keep_c[held] = False
        mk = mask & keep_c[None, :]
        r_sel = keep_c[y_real]
        f_sel = keep_c[y_frag]
        print(f"  fold {f}: {len(held)} bins held out", flush=True)
        net = train(x_real[r_sel], y_real[r_sel], s_real[r_sel],
                    lambda sd, sel=f_sel: bank_x(sd, sel), y_frag[f_sel], s_frag[f_sel], mk,
                    seed=f + 1)  # fmt: skip
        # held-out rows: real members and fragments (one fresh depth draw)
        hr_ = ~r_sel
        hf = ~f_sel
        xh = np.vstack([x_real[hr_], bank_x(999, hf)])
        sh = np.concatenate([s_real[hr_], s_frag[hf]])
        bh = np.concatenate([u.lengths[real][hr_], bank["length"][hf]])
        best, prob = predict(net, xh, sh, mk)
        fa_p.append(prob)
        fa_ok.append(comp.is_bin[best])
        fa_bp.append(bh.astype(np.float64))
        fa_band.append(R.band_of(bh))
    fa_p, fa_ok = np.concatenate(fa_p), np.concatenate(fa_ok)
    fa_bp, fa_band = np.concatenate(fa_bp), np.concatenate(fa_band)
    # Final model on everything.
    print("  final model", flush=True)
    net = train(x_real, y_real, s_real, bank_x, y_frag, s_frag, mask, seed=0)
    rows = np.flatnonzero((u.bin < 0) & (u.lengths >= 500))
    xq = feat(u.kmer4[rows], u.depth[rows], u.lengths[rows])
    best, prob = predict(net, xq, u.sample[rows], mask)
    band = R.band_of(u.lengths[rows])
    n_el = int(u.eligible.sum())
    out = {"run": u.record["run_id"], "base": base}
    for alpha in ALPHAS:
        theta = {}
        for b in range(6):
            m = fa_band == b
            if m.sum() >= 200:
                theta[b] = threshold_for(fa_p[m], fa_ok[m], fa_bp[m], alpha)
        th = np.array([theta.get(int(b), 1.01) for b in band])
        ok = comp.is_bin[best] & (prob >= th)
        extra = {}
        for i, j in zip(rows[ok], best[ok], strict=True):
            if i < n_el:
                fam = set(markers.indices[markers.indptr[i]:markers.indptr[i + 1]].tolist())
                if fam & comp.families[j]:
                    continue
            extra[int(i)] = int(comp.bin_index[j])
        numbers, _ = score(u, u.binning(extra))
        j = judge(u0, fused | extra, major, has_bin)
        name = f"{'F+' if fusion else ''}R2-a{alpha}"
        out[name] = numbers | j | {"theta": theta}
        report(site, name, numbers, base, j)
    tag = "-fusion" if fusion else ""
    (HERE / f"arms-r2{tag}-{site}.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"{site}: R2 took {(time.perf_counter() - t_start) / 60:.0f} min", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], "--fusion" in sys.argv[2:])
