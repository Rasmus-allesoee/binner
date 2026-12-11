"""E063: D041's recruitment, step by step on S4's bins, with hooks for E063's arms.

Truth is used only to score (`score`, `judge`); the recruiters read none.

`setup(site)` builds what `binner.recruit.recruit` sees in the pipeline, as E062's
`final.py --s4` does: the recruitment universe (the run's eligible contigs in its order,
then the 500-999 bp contigs), S4's bins, the run's pool and marker table, and the `sam`
depth as float64. The 4-mer counts come from E062's universe cache, which equal
`binner.features.kmer_count_matrix` (E062).

`fragments(st, u, comp, noise)` is `binner.recruit.fragments` with the fragments' 4-mers
counted by E062's Rust `seqtools` instead of from Python strings. It makes the same random
draws in the same order, so its output is the same.

`run(st, ...)` runs D041's recruiter step by step. Hooks replace the fusion rule or the
margins; with none it must reproduce `final.py --s4` (182, 237, 213 NC).

`score_x` is `binner.recruit.score_sample` where each row may exclude one component
(fusion by recruitment, and R1 on R2's calibration folds).
"""

from __future__ import annotations

import dataclasses
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
E062 = ROOT / "experiments" / "E062-recruitment"
sys.path.insert(0, str(E062))

import binner.recruit as BR  # noqa: E402
from arms import judge, report  # noqa: E402,F401
from binner.io import read_bins, read_depth  # noqa: E402
from common import SCRATCH as S62  # noqa: E402
from common import (  # noqa: E402,F401
    DESIGN,
    HOLDOUT,
    SITES,
    best_bin,
    bin_majority,
    c61,
    d51,
    load,
    relation,
    score,
)
from final import _with_bins  # noqa: E402

SCRATCH = ROOT / "scratch" / "E063"
TOOL = ROOT / "scratch" / "E062" / "target" / "release" / "seqtools"

# The `sam` runs record `configs/default.yaml`, which D041 changed. Their digest
# (60372490793e) is D032's configuration, kept as `configs/e053.yaml`: point the records
# there so E051's `Run` finds the config it ran with.
_latest = d51.latest


def _latest_d032(ds_id: str, label: str):
    from binner.pipeline import Config

    rec = _latest(ds_id, label)
    if rec and Config.from_yaml(rec["config"]["path"]).digest() != rec["config"]["digest"]:
        alt = "configs/e053.yaml"
        if Config.from_yaml(alt).digest() == rec["config"]["digest"]:
            rec = rec | {"config": rec["config"] | {"path": alt}}
    return rec


d51.latest = _latest_d032


@dataclasses.dataclass
class State:
    site: str
    v: object  # E062's truth universe with S4's bins
    U: BR.Universe  # what the product's recruiter sees (S4's bins)
    pool: list
    markers: object
    params: BR.RecruitParams
    n_bins: int
    base: dict  # S4's bins scored
    major: np.ndarray
    has_bin: set


def setup(site: str) -> State:
    t0 = time.perf_counter()
    u = load(site)
    run_id = u.record["run_id"]
    bins = read_bins(S62 / site / f"bins-S4-{run_id}.tsv")
    names = sorted(set(bins.values()))
    index = {b: i for i, b in enumerate(names)}
    row = {c: i for i, c in enumerate(u.ids)}
    members = [[] for _ in names]
    for c, b in bins.items():
        members[index[b]].append(row[c])
    members = [np.array(sorted(m), dtype=np.int64) for m in members]
    v = _with_bins(u, members)
    depth = read_depth(c61.depth_path(u.record)).rows(u.ids)
    bin_of = np.full(u.n, -1, dtype=np.int64)
    for b, m in enumerate(members):
        bin_of[m] = b
    U = BR.Universe(u.lengths.astype(np.int64), u.sample.astype(np.int64),
                    u.kmer4.astype(np.float32), np.asarray(depth, dtype=np.float64), bin_of,
                    int(u.eligible.sum()))  # fmt: skip
    base, _ = score(v, v.binning())
    major, _ = bin_majority(v)
    st = State(site, v, U, u.run.pool(), d51.marker_counts(u.run),
               BR.RecruitParams(seed=u.run.config.seed), len(members), base, major,
               set(best_bin(v)))  # fmt: skip
    print(f"{site}: state ready in {time.perf_counter() - t0:.0f} s; S4 base NC {base['nc']}",
          flush=True)  # fmt: skip
    return st


def copy_universe(U: BR.Universe) -> BR.Universe:
    return dataclasses.replace(U, bin=U.bin.copy())


# --- fragments with the Rust counter ------------------------------------------------------


def count_fragments(st: State, parents, start, length, tag: str) -> np.ndarray:
    """Canonical 4-mer counts of sequence slices (seqtools), (n, 136) float32."""
    work = SCRATCH / st.site
    work.mkdir(parents=True, exist_ok=True)
    listing = work / f"frag-{tag}.tsv"
    ids = st.v.ids
    with open(listing, "w") as fh:
        for p, s, n in zip(parents, start, length, strict=True):
            fh.write(f"{ids[p]}\t{s}\t{n}\n")
    prefix = work / f"frag-{tag}"
    subprocess.run([str(TOOL), "fragments", str(st.v.ds.path("contigs")), str(listing),
                    str(prefix)], check=True, stdout=subprocess.DEVNULL)  # fmt: skip
    k = np.fromfile(f"{prefix}.u16", dtype="<u2").reshape(len(parents), 648)[:, :136]
    out = k.astype(np.float32)
    listing.unlink()
    Path(f"{prefix}.u16").unlink()
    return out


def fragments(st: State, u: BR.Universe, comp, noise, per_contig: int = 2,
              seed: int | None = None) -> BR.Universe:  # fmt: skip
    """`binner.recruit.fragments`, counting with seqtools (same draws, same order)."""
    p = st.params
    rng = np.random.default_rng(p.seed if seed is None else seed)
    parents = np.repeat(np.flatnonzero(u.bin >= 0), per_contig)
    parents = parents[u.lengths[parents] > p.min_length]
    lmax = np.minimum(2500, u.lengths[parents] - 1)
    length = np.exp(rng.uniform(np.log(p.min_length), np.log(lmax))).astype(np.int64)
    start = (rng.uniform(0, 1, len(parents)) * (u.lengths[parents] - length + 1)).astype(np.int64)
    kmer4 = count_fragments(st, parents, start, length, "cal")
    lf = length.astype(np.float64)
    o = rng.normal(-noise.bias / lf, np.sqrt(noise.v_o))
    mean = u.depth[parents] * (lf[:, None] / BR.READ_LENGTH) * np.exp(o)[:, None]
    lam = rng.gamma(shape=noise.size[None, :], scale=np.maximum(mean, 1e-12) / noise.size[None, :])
    depth = rng.poisson(lam) * (BR.READ_LENGTH / lf[:, None])
    return BR.Universe(
        np.concatenate([u.lengths, length]),
        np.concatenate([u.samples, u.samples[parents]]),
        np.vstack([u.kmer4, kmer4]),
        np.vstack([u.depth, depth]),
        np.concatenate([u.bin, u.bin[parents]]),
        u.n_eligible,
    )


# --- scoring with an excluded component per row -----------------------------------------------


def _shortlist_x(u, rows, comp, cand, noise, excl_local, k_depth=8, k_comp=4):
    k_all = len(cand)
    w = noise.weight
    x = np.log(u.depth[rows] + 0.1)
    y = np.log(comp.abund[cand] + 0.1)
    dist = (w * x * x).sum(axis=1)[:, None] + (w * y * y).sum(axis=1)[None, :] - 2 * (x * w) @ y.T
    cmp = u.kmer4[rows] @ comp.logp[cand].T
    has = np.flatnonzero(excl_local >= 0)
    dist[has, excl_local[has]] = np.inf
    cmp[has, excl_local[has]] = -np.inf
    pick = np.zeros(dist.shape, dtype=bool)
    kd, kc = min(k_depth, k_all), min(k_comp, k_all)
    np.put_along_axis(pick, np.argpartition(dist, kd - 1, axis=1)[:, :kd], True, axis=1)
    np.put_along_axis(pick, np.argpartition(-cmp, kc - 1, axis=1)[:, :kc], True, axis=1)
    pick[has, excl_local[has]] = False
    key = np.where(pick, -np.inf, dist)
    key[has, excl_local[has]] = np.inf
    k = min(k_depth + k_comp, k_all - (1 if len(has) else 0))
    if k < 1:
        return np.zeros((len(rows), 0), dtype=np.int64)
    return np.argpartition(key, k - 1, axis=1)[:, :k]


def score_x(u, s: int, rows, comp, noise, tau: float, excl=None, chunk: int = 4000,
            allowed=None) -> dict:  # fmt: skip
    """Best component, margin and deviance for rows of sample s; excl[i] (a component
    index, -1 for none) is removed from row i's competitors, and only components with
    `allowed` (a boolean per component, if given) compete."""
    cand = np.flatnonzero((comp.sample == s) & (True if allowed is None else allowed))
    n = len(rows)
    out = {"best": np.full(n, -1, dtype=np.int64), "margin": np.full(n, np.nan),
           "deviance": np.full(n, np.nan), "second": np.full(n, -1, dtype=np.int64)}  # fmt: skip
    if excl is None:
        excl = np.full(n, -1, dtype=np.int64)
    local_of = np.full(len(comp.sample), -1, dtype=np.int64)
    local_of[cand] = np.arange(len(cand))
    if len(cand) == 0:
        return out
    for a in range(0, n, chunk):
        rr = rows[a : a + chunk]
        ex = excl[a : a + chunk]
        exl = np.where(ex >= 0, local_of[np.maximum(ex, 0)], -1)
        local = _shortlist_x(u, rr, comp, cand, noise, exl)
        if local.shape[1] == 0:
            continue
        c2 = cand[local]
        ll, dev = BR.loglik(u, rr, comp, c2, noise, tau)
        ll[(c2 == ex[:, None]) & (ex[:, None] >= 0)] = -np.inf
        idx = np.arange(len(rr))
        if ll.shape[1] == 1:
            best = np.zeros(len(rr), dtype=np.int64)
            margin = np.full(len(rr), np.inf)
            second = np.full(len(rr), -1, dtype=np.int64)
        else:
            top2 = np.argpartition(-ll, 1, axis=1)[:, :2]
            v2 = np.take_along_axis(ll, top2, axis=1)
            o0 = np.argmax(v2, axis=1)
            best = top2[idx, o0]
            second = c2[idx, top2[idx, 1 - o0]]
            margin = v2.max(axis=1) - v2.min(axis=1)
        out["best"][a : a + chunk] = c2[idx, best]
        out["second"][a : a + chunk] = second
        out["margin"][a : a + chunk] = margin
        out["deviance"][a : a + chunk] = dev[idx, best]
    return out


# --- calibration rows (leave one bin out), as binner.recruit.calibrate -------------------------


def cal_rows(ua: BR.Universe, comp, noise, p: BR.RecruitParams, max_rows: int = 60_000) -> dict:
    """The rows `binner.recruit.calibrate` scores, with their outcome and landing component."""
    rng = np.random.default_rng(p.seed)
    mem = np.flatnonzero(ua.bin >= 0)
    band_all = BR.band_of(ua.lengths[mem])
    keep = []
    for b in np.unique(band_all):
        idx = mem[band_all == b]
        keep.append(np.sort(rng.choice(idx, max_rows, replace=False)) if len(idx) > max_rows
                    else idx)  # fmt: skip
    mem = np.sort(np.concatenate(keep)) if keep else mem
    chi = stats.chi2.ppf(1 - p.alpha_t, df=float(noise.weight.sum()))
    parts = {k: [] for k in ("row", "margin", "ok", "bp", "band", "best", "deviance")}
    for s in np.unique(ua.samples[mem]):
        rs = mem[ua.samples[mem] == s]
        sc = BR.score_sample(ua, s, rs, comp, noise, p.tau, exclude=ua.bin[rs])
        best = np.maximum(sc["best"], 0)
        parts["row"].append(rs)
        parts["margin"].append(sc["margin"])
        parts["ok"].append((sc["best"] >= 0) & comp.is_bin[best] & (sc["deviance"] <= chi))
        parts["bp"].append(ua.lengths[rs].astype(np.float64))
        parts["band"].append(BR.band_of(ua.lengths[rs]))
        parts["best"].append(sc["best"])
        parts["deviance"].append(sc["deviance"])
    return {k: np.concatenate(v) for k, v in parts.items()}


def site_margins(cal: dict, alpha: float) -> dict:
    """binner.recruit.calibrate's margins from the calibration rows."""
    margins = {}
    for b in range(len(BR.BAND_EDGES) + 1):
        m = cal["band"] == b
        if m.sum() >= 200:
            margins[b] = BR._margin_for(cal["margin"][m], cal["ok"][m], cal["bp"][m], alpha)
    if margins:
        measured = sorted(margins)
        for b in range(len(BR.BAND_EDGES) + 1):
            if b not in margins:
                margins[b] = margins[min(measured, key=lambda x: (abs(x - b), -x))]
    return margins


def support_groups(comp, edges: tuple) -> np.ndarray:
    """A group per component: how many samples cover it (plain depth >= 1), cut at `edges`
    (e.g. (2, 4): groups 0-1, 2-3 and >= 4 samples)."""
    half = comp.abund.shape[1] // 2
    n = (comp.abund[:, :half] >= 1.0).sum(axis=1)
    return np.searchsorted(np.array(edges), n, side="right")


def grouped_margins(cal: dict, comp, group: np.ndarray, alpha: float, lengths) -> dict:
    """Margins per (band, group). In each band the false-accept budget alpha is split between
    the groups by their bins' bp (Mondrian calibration with a shared budget): group g's
    margin is the smallest whose false accepts landing on g are at most alpha * w_g of the
    band's held-out bp. Bands with fewer than 200 rows borrow the nearest band's margins."""
    bins = np.flatnonzero(comp.is_bin)
    size = np.zeros(len(comp.members))
    for j in bins:
        size[j] = float(lengths[comp.members[j]].sum())
    land = group[np.maximum(cal["best"], 0)]
    groups = np.unique(group[bins])
    w = {int(g): size[bins][group[bins] == g].sum() / size[bins].sum() for g in groups}
    out = {}
    measured = []
    for b in range(len(BR.BAND_EDGES) + 1):
        m = cal["band"] == b
        if m.sum() < 200:
            continue
        measured.append(b)
        for g in groups:
            ok = cal["ok"][m] & (land[m] == g)
            out[(b, int(g))] = BR._margin_for(cal["margin"][m], ok, cal["bp"][m], alpha * w[int(g)])
    for b in range(len(BR.BAND_EDGES) + 1):
        if b not in measured and measured:
            nb = min(measured, key=lambda x: (abs(x - b), -x))
            for g in groups:
                out[(b, int(g))] = out[(nb, int(g))]
    return out


# --- the step -------------------------------------------------------------------------------


def query(u: BR.Universe, comp, noise, p: BR.RecruitParams) -> dict:
    """R1's scores of every unbinned contig >= min_length, per sample."""
    rows = np.flatnonzero((u.bin < 0) & (u.lengths >= p.min_length))
    parts = {k: [] for k in ("row", "best", "margin", "deviance", "second")}
    for s in np.unique(u.samples[rows]):
        rs = rows[u.samples[rows] == s]
        sc = score_x(u, s, rs, comp, noise, p.tau)
        parts["row"].append(rs)
        for k in ("best", "margin", "deviance", "second"):
            parts[k].append(sc[k])
    return {k: np.concatenate(v) for k, v in parts.items()}


def comp_g(u, rows: np.ndarray, comps: np.ndarray, comp, chunk: int = 50_000) -> np.ndarray:
    """4-mer G statistic of each row against its component's frequencies:
    2 sum_k n_k log(n_k / (N p_k)). Large means the contig's 4-mers are atypical."""
    out = np.zeros(len(rows))
    for a in range(0, len(rows), chunk):
        n = u.kmer4[rows[a : a + chunk]].astype(np.float64)
        tot = n.sum(axis=1, keepdims=True)
        lp = comp.logp[np.maximum(comps[a : a + chunk], 0)]
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.where(n > 0, n * (np.log(np.where(n > 0, n, 1.0)) - np.log(tot) - lp), 0.0)
        out[a : a + chunk] = 2.0 * t.sum(axis=1)
    return out


def comp_limits(ua, comp, alpha_c: float, seed: int, max_rows: int = 60_000) -> dict:
    """Per length band, the 1 - alpha_c quantile of the bins' own members' and fragments'
    G against their own bin (truth-free typicality limits)."""
    rng = np.random.default_rng(seed + 7)
    mem = np.flatnonzero(ua.bin >= 0)
    band = BR.band_of(ua.lengths[mem])
    out = {}
    for b in np.unique(band):
        idx = mem[band == b]
        if len(idx) > max_rows:
            idx = rng.choice(idx, max_rows, replace=False)
        g = comp_g(ua, idx, ua.bin[idx], comp)  # bins are components 0..n_bins-1
        out[int(b)] = float(np.quantile(g, 1 - alpha_c))
    return out


def comp_ok(u, rows, comps, comp, limits: dict) -> np.ndarray:
    lim = np.array([limits.get(int(b), np.inf) for b in BR.band_of(u.lengths[rows])])
    return comp_g(u, rows, comps, comp) <= lim


def decide(u: BR.Universe, comp, q: dict, margins, chi: float, markers, ok_extra=None) -> dict:
    """R1's decision: {row: bin index}. `margins` is {band: m} or a per-row array."""
    band = BR.band_of(u.lengths[q["row"]])
    need = (margins if isinstance(margins, np.ndarray)
            else np.array([margins.get(int(b), np.inf) for b in band]))  # fmt: skip
    best = np.maximum(q["best"], 0)
    ok = (q["best"] >= 0) & comp.is_bin[best] & (q["margin"] >= need) & (q["deviance"] <= chi)
    if ok_extra is not None:
        ok &= ok_extra
    out = {}
    for i, j in zip(q["row"][ok], best[ok], strict=True):
        if i < u.n_eligible:
            fam = markers.indices[markers.indptr[i] : markers.indptr[i + 1]]
            if (comp.families[j][fam] > 0).any():
                continue
        out[int(i)] = int(comp.bin_index[j])
    return out


@dataclasses.dataclass
class Result:
    U: BR.Universe  # after fusion
    comp0: object
    fused: dict  # background component (comp0 index) -> bin component (comp0 index)
    comp: object  # after fusion
    noise: object
    cal: dict
    margins: dict
    q: dict
    chi: float
    fused_rows: dict  # row -> bin index
    recruits: dict  # row -> bin index
    limits: dict | None = None


def run(st: State, fuse_fn=None, margins_fn=None, verbose: bool = True,
        alpha_c: float | None = None, groups: tuple | None = None) -> Result:  # fmt: skip
    """D041's recruiter; `fuse_fn(st, U, comp0) -> {q: j}` and `margins_fn(st, U, comp, cal)
    -> margins` replace fusion and the site margins. With `alpha_c`, a 4-mer typicality
    gate (G within the members' 1 - alpha_c quantile) joins the deviance test, in the
    calibration and in the decision."""
    t0 = time.perf_counter()
    p = st.params
    U = copy_universe(st.U)
    comp0 = BR.components(U, st.pool, st.markers, st.n_bins, p)
    fused = BR.fuse(comp0, p) if fuse_fn is None else fuse_fn(st, U, comp0)
    fused_rows = {}
    for qc, j in fused.items():
        for r in comp0.members[qc]:
            fused_rows[int(r)] = int(comp0.bin_index[j])
            U.bin[r] = comp0.bin_index[j]
    comp = BR.components(U, st.pool, st.markers, st.n_bins, p) if fused else comp0
    noise = BR.fit_noise(U, comp, BR.column_weights(U.depth.shape[1], p.depth_columns), p.seed)
    ua = fragments(st, U, comp, noise)
    cal = cal_rows(ua, comp, noise, p)
    limits = None
    gate_q = None
    if alpha_c is not None:
        limits = comp_limits(ua, comp, alpha_c, p.seed)
        cal["ok"] = cal["ok"] & comp_ok(ua, cal["row"], cal["best"], comp, limits)
    margins = site_margins(cal, p.alpha) if margins_fn is None else margins_fn(st, U, comp, cal)
    chi = float(stats.chi2.ppf(1 - p.alpha_t, df=float(noise.weight.sum())))
    q = query(U, comp, noise, p)
    if limits is not None:
        gate_q = comp_ok(U, q["row"], q["best"], comp, limits)
    use = margins
    if groups is not None:
        grp = support_groups(comp, groups)
        gm = grouped_margins(cal, comp, grp, p.alpha, U.lengths)
        band = BR.band_of(U.lengths[q["row"]])
        g_q = grp[np.maximum(q["best"], 0)]
        use = np.array([gm.get((int(b), int(g)), np.inf) for b, g in zip(band, g_q, strict=True)])
        margins = {f"{b}|{g}": round(m, 2) for (b, g), m in sorted(gm.items())}
    recruits = decide(U, comp, q, use, chi, st.markers, gate_q)
    if verbose:
        print(f"{st.site}: fused {len(fused)} components ({len(fused_rows)} contigs), "
              f"recruited {len(recruits)}; {time.perf_counter() - t0:.0f} s", flush=True)  # fmt: skip
    return Result(U, comp0, fused, comp, noise, cal, margins, q, chi, fused_rows, recruits,
                  limits)


def evaluate(st: State, name: str, extra: dict, quiet: bool = False) -> dict:
    """Harness numbers and truth judgements of a set of additions to S4's bins."""
    numbers, _ = score(st.v, st.v.binning(extra))
    j = judge(st.v, extra, st.major, st.has_bin)
    if not quiet:
        report(st.site, name, numbers, st.base, j)
    return numbers | j
