"""The learned recruiter (E063): a softmax regression of the run's own bins, per sample.

Purpose. After selection and fusion (`binner.recruit`), decide which selected bin, if any,
an unbinned contig joins. A classifier trained on v0's own components (the selected bins
and the background components) chooses among them. The likelihood recruiter's genome
models veto choices whose depth does not fit, and held-out bins calibrate the rejection.
E063 found that a linear softmax matches a two-hidden-layer network here and is better
calibrated, so this is plain numpy: no deep-learning framework.

Method.
1. *Features* per contig: log 4-mer frequencies (pseudocount 1) and log(depth + 0.05) for
   every depth column, each z-scored with the eligible contigs' mean and SD, then
   log(length) - 8.
2. *Training rows:* every component member (label: its component), and `VIEWS`
   sub-fragments per member (500-2,500 bp, log-uniform length, uniform start; 4-mers
   from the sequence). Fragment depth is re-simulated from the parent's every epoch with
   the recruiter's noise model: dynamic views (CompleteBin's idea, as augmentation), so
   the model sees each genome at many lengths and coverages.
3. *One softmax regression per sample* over that sample's components (a contig only
   competes with its own sample's bins): minibatch AdamW (batch 128, 5 epochs,
   one-cycle learning rate up to 2e-3 with cycled beta1, weight decay 1e-4), label
   smoothing 0.05.
4. *Calibration.* The selected bins are split into `FOLDS` folds. A model trained without
   a fold's bins scores their members and fragments (fresh depth): they stand for genomes
   without a bin. A row is a false accept if the model's choice is a selected bin and it
   passes the gates of step 5. Per length band, the threshold on the top-two logit gap is
   the smallest whose bp-weighted false-accept rate is at most `learned_alpha`.
5. *Decision.* An unbinned contig joins the final model's choice if that is a selected
   bin, its logit gap reaches the band's threshold, the likelihood recruiter's best
   component is the same bin (agreement), its depth deviance under that bin is within the
   chi-square limit (typicality), and (eligible contigs) it adds no duplicated marker
   family.

Inputs (`decide`): the recruitment universe after fusion (`binner.recruit.Universe`), the
contigs' sequences, the components, the noise model, the parameters, the marker table and
the likelihood recruiter's scores of the unbinned contigs. Output: {row: bin index} and
statistics (thresholds per band, training rows, seconds).
"""

from __future__ import annotations

import time
from collections.abc import Sequence

import numpy as np

from binner import recruit as R
from binner.features import kmer_count_matrix

EPOCHS = 5
BATCH = 128  # per sample: about the optimizer steps the shared network had at 1,024
LR = 2e-3
WEIGHT_DECAY = 1e-4
SMOOTHING = 0.05
FOLDS = 4
VIEWS = 2


class Featurizer:
    """z-scored log 4-mer frequencies, log depth and log length (statistics: eligible)."""

    def __init__(self, u: R.Universe):
        el = np.arange(u.n_eligible)
        t = self._tnf(u.kmer4[el])
        self.t_mu, self.t_sd = t.mean(0), t.std(0) + 1e-6
        d = np.log(u.depth[el] + 0.05)
        self.d_mu, self.d_sd = d.mean(0), d.std(0) + 1e-6

    @staticmethod
    def _tnf(k: np.ndarray) -> np.ndarray:
        c = k.astype(np.float64) + 1.0
        return np.log(c / c.sum(axis=1, keepdims=True))

    def tnf(self, kmer4: np.ndarray) -> np.ndarray:
        return ((self._tnf(kmer4) - self.t_mu) / self.t_sd).astype(np.float32)

    def rest(self, depth: np.ndarray, length: np.ndarray) -> np.ndarray:
        d = (np.log(np.asarray(depth, dtype=np.float64) + 0.05) - self.d_mu) / self.d_sd
        ln = (np.log(length.astype(np.float64)) - 8.0)[:, None]
        return np.hstack([d, ln]).astype(np.float32)


def simulate(parent_depth: np.ndarray, length: np.ndarray, noise: R.Noise, rng) -> np.ndarray:
    """Fragment depth from its parent's, thinned to the fragment's length: a contig scale
    and negative-binomial reads, as `binner.recruit.fragments`."""
    lf = length.astype(np.float64)
    o = rng.normal(-noise.bias / lf, np.sqrt(noise.v_o))
    mean = parent_depth * (lf[:, None] / R.READ_LENGTH) * np.exp(o)[:, None]
    lam = rng.gamma(shape=noise.size[None, :], scale=np.maximum(mean, 1e-12) / noise.size[None, :])
    return rng.poisson(lam) * (R.READ_LENGTH / lf[:, None])


def _schedule(steps: int):
    """PyTorch's OneCycleLR defaults (cosine; 30% warm-up from max/25 to max, then down to
    max/25e4), with beta1 cycled 0.95 -> 0.85 -> 0.95."""
    up = max(int(0.3 * steps) - 1, 1)
    t = np.arange(steps, dtype=np.float64)

    def cos(a, b, pct):
        return b + (a - b) / 2.0 * (1.0 + np.cos(np.pi * pct))

    lo, hi, end = LR / 25.0, LR, LR / 25.0 / 1e4
    first = t <= up
    pct1 = np.minimum(t / up, 1.0)
    pct2 = np.clip((t - up) / max(steps - 1 - up, 1), 0.0, 1.0)
    lr = np.where(first, cos(lo, hi, pct1), cos(hi, end, pct2))
    beta1 = np.where(first, cos(0.95, 0.85, pct1), cos(0.85, 0.95, pct2))
    return lr, beta1


def train(x_epoch, y: np.ndarray, k: int, d: int, rng) -> tuple[np.ndarray, np.ndarray]:
    """A softmax regression (weights, bias) over k classes of d features by minibatch AdamW.

    `x_epoch(epoch)` gives the feature rows for that epoch (fragments' depth re-drawn);
    `y` their class indices (the same every epoch). Bias correction as PyTorch's Adam
    (1 - beta1**step with the current beta1)."""
    bound = 1.0 / np.sqrt(d)
    w = rng.uniform(-bound, bound, (d, k)).astype(np.float64)
    b = rng.uniform(-bound, bound, k)
    m_w, v_w, m_b, v_b = np.zeros_like(w), np.zeros_like(w), np.zeros(k), np.zeros(k)
    n = len(y)
    per = (n + BATCH - 1) // BATCH
    lr, beta1 = _schedule(EPOCHS * per)
    target_off = SMOOTHING / k
    step = 0
    for epoch in range(EPOCHS):
        x = x_epoch(epoch)
        order = rng.permutation(n)
        for a in range(0, n, BATCH):
            idx = order[a : a + BATCH]
            xb = x[idx].astype(np.float64)
            z = xb @ w + b
            z -= z.max(axis=1, keepdims=True)
            p = np.exp(z)
            p /= p.sum(axis=1, keepdims=True)
            g = p - target_off
            g[np.arange(len(idx)), y[idx]] -= 1.0 - SMOOTHING
            g /= len(idx)
            gw, gb = xb.T @ g, g.sum(axis=0)
            step += 1
            b1, b2, rate = beta1[step - 1], 0.999, lr[step - 1]
            w *= 1.0 - rate * WEIGHT_DECAY
            b *= 1.0 - rate * WEIGHT_DECAY
            for prm, grad, m_, v_ in ((w, gw, m_w, v_w), (b, gb, m_b, v_b)):
                m_ *= b1
                m_ += (1.0 - b1) * grad
                v_ *= b2
                v_ += (1.0 - b2) * grad * grad
                corr1 = 1.0 - b1**step
                corr2 = 1.0 - b2**step
                prm -= rate * (m_ / corr1) / (np.sqrt(v_ / corr2) + 1e-8)
    return w, b


def predict(w: np.ndarray, b: np.ndarray, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Each row's class with the largest logit, and the gap to the second (inf if k = 1)."""
    z = x.astype(np.float64) @ w + b
    if z.shape[1] == 1:
        return np.zeros(len(x), dtype=np.int64), np.full(len(x), np.inf)
    top2 = np.argpartition(-z, 1, axis=1)[:, :2]
    v2 = np.take_along_axis(z, top2, axis=1)
    first = np.argmax(v2, axis=1)
    return top2[np.arange(len(x)), first], v2.max(axis=1) - v2.min(axis=1)


def _bank(u: R.Universe, seqs: Sequence[str], rows: np.ndarray, rng) -> dict:
    parents = np.repeat(rows, VIEWS)
    lmax = np.clip(u.lengths[parents] - 1, 500, 2500)  # a 500 bp member is its own fragment
    length = np.exp(rng.uniform(np.log(500), np.log(lmax))).astype(np.int64)
    start = (rng.uniform(0, 1, len(parents)) * (u.lengths[parents] - length + 1)).astype(np.int64)
    pieces = [seqs[q][s : s + n] for q, s, n in zip(parents, start, length, strict=True)]
    return {"parent": parents, "length": length,
            "kmer4": kmer_count_matrix(pieces, 4).astype(np.float32)}  # fmt: skip


def _with_rows(u: R.Universe, kmer4, depth, lengths, samples) -> R.Universe:
    return R.Universe(np.concatenate([u.lengths, lengths]), np.concatenate([u.samples, samples]),
                      np.vstack([u.kmer4, kmer4]), np.vstack([u.depth, depth]),
                      np.concatenate([u.bin, np.full(len(lengths), -1, dtype=np.int64)]),
                      u.n_eligible)  # fmt: skip


def _gates(u: R.Universe, s: int, rows, choice, comp, noise, tau, chi, allowed=None):
    """Agreement with the likelihood recruiter's best component, and depth typicality."""
    best = R.score_sample(u, s, rows, comp, noise, tau, allowed=allowed)["best"]
    ok = choice >= 0
    dev = np.full(len(rows), np.inf)
    if ok.any():
        _, stat = R.loglik(u, rows[ok], comp, choice[ok][:, None], noise, tau)
        dev[ok] = stat[:, 0]
    return ok & (best == choice) & (dev <= chi)


def decide(
    u: R.Universe,
    seqs: Sequence[str],
    comp: R.Components,
    noise: R.Noise,
    p: R.RecruitParams,
    markers,
    chi: float,
    query: np.ndarray,
) -> tuple[dict, dict]:
    """The learned recruiter's additions {row: bin index} for the unbinned `query` rows."""
    t0 = time.perf_counter()
    rng = np.random.default_rng(p.seed)
    feat = Featurizer(u)
    label = np.full(len(u.lengths), -1, dtype=np.int64)
    for j, m in enumerate(comp.members):
        label[m] = j
    real = np.flatnonzero(label >= 0)
    bank = _bank(u, seqs, real, rng)
    t_real, r_real = feat.tnf(u.kmer4[real]), feat.rest(u.depth[real], u.lengths[real])
    t_frag = feat.tnf(bank["kmer4"])
    s_real, s_frag = u.samples[real], u.samples[bank["parent"]]
    y_real, y_frag = label[real], label[bank["parent"]]
    bins = np.flatnonzero(comp.is_bin)
    fold = np.random.default_rng(p.seed).integers(0, FOLDS, len(bins))
    cal = {k: [] for k in ("gap", "ok", "bp", "band")}

    def fit(s: int, classes: np.ndarray, epoch_seed: int):
        """Train sample s's model over `classes` (component indices)."""
        local = np.full(len(comp.members), -1, dtype=np.int64)
        local[classes] = np.arange(len(classes))
        rr = (s_real == s) & (local[y_real] >= 0)
        ff = (s_frag == s) & (local[y_frag] >= 0)
        y = np.concatenate([local[y_real[rr]], local[y_frag[ff]]])
        xr = np.hstack([t_real[rr], r_real[rr]])
        par, ln = bank["parent"][ff], bank["length"][ff]
        sim = np.random.default_rng(epoch_seed)

        def x_epoch(epoch: int):
            dep = simulate(u.depth[par], ln, noise, sim)
            return np.vstack([xr, np.hstack([t_frag[ff], feat.rest(dep, ln)])])

        d = t_real.shape[1] + r_real.shape[1]
        return train(x_epoch, y, len(classes), d, np.random.default_rng(epoch_seed + 1))

    for f in range(FOLDS):
        keep = np.ones(len(comp.members), dtype=bool)
        keep[bins[fold == f]] = False
        held_r = ~keep[y_real]
        held_f = ~keep[y_frag]
        dep_h = simulate(u.depth[bank["parent"][held_f]], bank["length"][held_f], noise,
                         np.random.default_rng(p.seed + 1000 + f))  # fmt: skip
        uh = _with_rows(u, bank["kmer4"][held_f], dep_h, bank["length"][held_f], s_frag[held_f])
        rows_h = np.concatenate([real[held_r], len(u.lengths) + np.arange(int(held_f.sum()))])
        x_frag = np.hstack([t_frag[held_f], feat.rest(dep_h, bank["length"][held_f])])
        x_h = np.vstack([np.hstack([t_real[held_r], r_real[held_r]]), x_frag])
        s_h = uh.samples[rows_h]
        for s in np.unique(s_h):
            classes = np.flatnonzero((comp.sample == s) & keep)
            m = s_h == s
            if len(classes) < 2:
                continue
            w, b = fit(int(s), classes, p.seed * 1000 + 10 * f + int(s))
            c_local, gap = predict(w, b, x_h[m])
            choice = classes[c_local]
            ok = comp.is_bin[choice] & _gates(uh, int(s), rows_h[m], choice, comp, noise, p.tau,
                                              chi, allowed=keep)  # fmt: skip
            cal["gap"].append(gap)
            cal["ok"].append(ok)
            cal["bp"].append(uh.lengths[rows_h[m]].astype(np.float64))
            cal["band"].append(R.band_of(uh.lengths[rows_h[m]]))
    stats_ = {"learned_training_rows": int(len(real) + len(bank["parent"]))}
    if not cal["gap"]:
        return {}, stats_ | {"learned_seconds": round(time.perf_counter() - t0, 1)}
    cal = {k: np.concatenate(v) for k, v in cal.items()}
    theta = {}
    for band in range(len(R.BAND_EDGES) + 1):
        m = cal["band"] == band
        if m.sum() >= 200:
            theta[band] = R._margin_for(cal["gap"][m], cal["ok"][m], cal["bp"][m], p.learned_alpha)
    if not theta:
        return {}, stats_ | {"learned_seconds": round(time.perf_counter() - t0, 1)}
    measured = sorted(theta)
    for band in range(len(R.BAND_EDGES) + 1):
        if band not in theta:
            theta[band] = theta[min(measured, key=lambda x: (abs(x - band), -x))]
    out = {}
    for s in np.unique(u.samples[query]):
        classes = np.flatnonzero(comp.sample == s)
        if len(classes) < 2:
            continue
        w, b = fit(int(s), classes, p.seed * 1000 + 999 + int(s))
        rows = query[u.samples[query] == s]
        x = np.hstack([feat.tnf(u.kmer4[rows]), feat.rest(u.depth[rows], u.lengths[rows])])
        c_local, gap = predict(w, b, x)
        choice = classes[c_local]
        need = np.array([theta[int(band)] for band in R.band_of(u.lengths[rows])])
        ok = comp.is_bin[choice] & (gap >= need)
        ok &= _gates(u, int(s), rows, choice, comp, noise, p.tau, chi)
        for i, j in zip(rows[ok], choice[ok], strict=True):
            if i < u.n_eligible:
                fam = markers.indices[markers.indptr[i] : markers.indptr[i + 1]]
                if (comp.families[j][fam] > 0).any():
                    continue
            out[int(i)] = int(comp.bin_index[j])
    stats_ |= {"learned_thresholds": {str(k): round(v, 3) for k, v in sorted(theta.items())},
               "learned_seconds": round(time.perf_counter() - t0, 1)}  # fmt: skip
    return out, stats_
