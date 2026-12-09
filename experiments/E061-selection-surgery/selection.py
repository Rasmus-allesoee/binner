"""E061: selection variants (the note's S1-S3), truth-free.

`ranked_dastool` is `binner.select.dastool` (DAS Tool's trim-and-rescore cherry pick)
with one change: the order in which bins are picked comes from a `rank` function of a
bin's marker quality, DAS Tool score, N50 and size (smaller keys first). With `rank=None`
it is DAS Tool itself, as configured (checked equal to `binner.select.dastool` on the
logged pools before any variant is scored). The stopping rule and the emission threshold
stay DAS Tool's: they read the DAS Tool score, whatever the order.

- `nc_first` (S1): bins whose marker estimates meet the NC thresholds (completeness >=
  90%, contamination <= 5%) first, each group in DAS Tool's order.
- `nc_first_by_size` (S3): the same, but the estimated-NC bins larger first.
- `global_nc` (S2): per sample, an integer program (HiGHS) picks the disjoint set of
  estimated-NC candidates with the most members (ties by DAS Tool score); DAS Tool then
  picks from the rest, trimmed of the chosen contigs.
"""

from __future__ import annotations

import heapq
from collections.abc import Callable, Sequence

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

from binner.select import DasToolParams, Quality, Selected, dastool, dastool_score, n50, quality

NC_COMPLETENESS, NC_CONTAMINATION = 90.0, 5.0

Rank = Callable[[Quality, float, int, int], tuple]


def estimated_nc(q: Quality) -> bool:
    return q.completeness >= NC_COMPLETENESS and q.contamination <= NC_CONTAMINATION


def dastool_rank(p: DasToolParams) -> Rank:
    size_first = p.tie_break == "size"

    def rank(q, score, bin_n50, size):
        return (-score, -size, -bin_n50) if size_first else (-score, -bin_n50, -size)

    return rank


def nc_first(p: DasToolParams) -> Rank:
    base = dastool_rank(p)

    def rank(q, score, bin_n50, size):
        return (0 if estimated_nc(q) else 1, *base(q, score, bin_n50, size))

    return rank


def nc_first_by_size(p: DasToolParams) -> Rank:
    base = dastool_rank(p)

    def rank(q, score, bin_n50, size):
        if estimated_nc(q):
            return (0, -size, -score, -bin_n50)
        return (1, *base(q, score, bin_n50, size))

    return rank


def ranked_dastool(
    candidates: Sequence[tuple[str, np.ndarray]],
    counts: sparse.csr_matrix,
    lengths: np.ndarray,
    params: DasToolParams | None = None,
    rank: Callable[[DasToolParams], Rank] | None = None,
) -> tuple[list[Selected], dict]:
    """DAS Tool's cherry pick with a pluggable pick order (see the module docstring)."""
    p = params or DasToolParams()
    key = (rank or dastool_rank)(p)
    n_families = counts.shape[1]
    has_marker = np.asarray(counts.sum(axis=1)).ravel() > 0
    seen: dict[bytes, str] = {}
    live: dict[str, set[int]] = {}
    for name, members in candidates:
        members = np.unique(np.asarray(members, dtype=np.int64))
        if members.size == 0 or not has_marker[members].any():
            continue
        k = members.tobytes()
        if k in seen:
            continue
        seen[k] = name
        live[name] = set(members.tolist())
    owners: dict[int, set[str]] = {}
    for name, members in live.items():
        for c in members:
            owners.setdefault(c, set()).add(name)
    names = list(live)
    rows = np.repeat(np.arange(len(names)), [len(live[n]) for n in names])
    cols = np.fromiter((c for n in names for c in live[n]), dtype=np.int64, count=len(rows))
    membership = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.int32), (rows, cols)), shape=(len(names), counts.shape[0])
    )
    bin_counts = np.asarray((membership @ counts).todense(), dtype=np.int64)
    family_counts = {n: bin_counts[i] for i, n in enumerate(names)}
    del membership, bin_counts
    evals: dict[str, tuple[Quality, float, int, int]] = {}
    version: dict[str, int] = dict.fromkeys(names, 0)
    trimmed: set[str] = set()
    heap: list = []

    def rescore(name: str) -> None:
        version[name] += 1
        evals.pop(name, None)
        members = live.get(name)
        if not members:
            return
        q = quality(family_counts[name], n_families)
        if q.unique == 0:
            return
        ls = lengths[np.fromiter(members, dtype=np.int64, count=len(members))]
        e = (q, dastool_score(q, p), n50(ls), int(ls.sum()))
        evals[name] = e
        heapq.heappush(heap, (*key(*e), name, version[name]))

    for name in names:
        rescore(name)
    selected: list[Selected] = []
    post = 0
    while heap:
        item = heapq.heappop(heap)
        name, v = item[-2], item[-1]
        if v != version[name] or name not in evals:
            continue
        q, score, bin_n50, size = evals[name]
        if not (score > min(0.0, p.score_threshold) and post <= p.max_iter_post_threshold):
            if rank is None:
                break
            continue  # a custom order may put a low-scoring bin before higher ones
        members = live.pop(name)
        evals.pop(name)
        version[name] += 1
        if score >= p.score_threshold:
            contigs = np.array(sorted(members), dtype=np.int64)
            selected.append(Selected(name, contigs, q, score, bin_n50, size, name in trimmed))
        else:
            post += 1
        affected: set[str] = set()
        for c in members:
            affected |= owners.pop(c, set())
        affected.discard(name)
        for other in affected:
            removed = live[other] & members
            live[other] -= removed
            idx = np.fromiter(removed, dtype=np.int64, count=len(removed))
            family_counts[other] = (
                family_counts[other] - np.asarray(counts[idx].sum(axis=0)).ravel()
            )
            trimmed.add(other)
            if not live[other]:
                del live[other]
            rescore(other)
    return selected, {"selected": len(selected), "picks_below_threshold": post}


def global_nc(
    candidates: Sequence[tuple[str, np.ndarray]],
    counts: sparse.csr_matrix,
    lengths: np.ndarray,
    params: DasToolParams | None = None,
) -> tuple[list[Selected], dict]:
    """S2: the most disjoint estimated-NC candidates (integer program), then DAS Tool."""
    p = params or DasToolParams()
    n_families = counts.shape[1]
    seen, chosen_from = set(), []
    for name, members in candidates:
        members = np.unique(np.asarray(members, dtype=np.int64))
        k = members.tobytes()
        if members.size == 0 or k in seen:
            continue
        seen.add(k)
        q = quality(np.asarray(counts[members].sum(axis=0)).ravel(), n_families)
        if q.unique and estimated_nc(q):
            chosen_from.append((name, members, q, dastool_score(q, p)))
    picked: list[Selected] = []
    used = np.zeros(counts.shape[0], dtype=bool)
    if chosen_from:
        n = len(chosen_from)
        rows = np.concatenate([m for _, m, _, _ in chosen_from])
        cols = np.repeat(np.arange(n), [len(m) for _, m, _, _ in chosen_from])
        by_contig = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)),
                                      shape=(counts.shape[0], n))  # fmt: skip
        shared = np.asarray(by_contig.sum(axis=1)).ravel() > 1
        scores = np.array([s for _, _, _, s in chosen_from])
        objective = -(1.0 + 1e-3 * scores)  # most bins first, then DAS Tool score
        constraints = []
        if shared.any():
            constraints.append(LinearConstraint(by_contig[shared], -np.inf, 1))
        result = milp(c=objective, constraints=constraints, integrality=np.ones(n),
                      bounds=Bounds(0, 1))  # fmt: skip
        if not result.success:
            raise RuntimeError(result.message)
        for i in np.flatnonzero(result.x > 0.5):
            name, members, q, score = chosen_from[i]
            ls = lengths[members]
            picked.append(Selected(name, members, q, score, n50(ls), int(ls.sum()), False))
            used[members] = True
    rest = []
    for name, members in candidates:
        members = np.asarray(members, dtype=np.int64)
        keep = members[~used[members]]
        if keep.size:
            rest.append((name, keep))
    more, stats = dastool(rest, counts, lengths, p)
    return picked + more, {"global": len(picked), **stats}
