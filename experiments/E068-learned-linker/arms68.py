"""E068 step 3b: link decisions on the candidate overlaps -> pieces -> clean reach.

Each arm chooses which cross-sample candidates may link (`links`) and which overlaps vote in
the ambiguity test (`voters`: the links plus, as in the product, same-sample overlaps within
the default tolerance). Pieces are then made by the product's own steps: ambiguous ends
(`binner.link._ambiguous_tolerant` at the default's ε), `_accept`, `_pieces`. Mutual-best
arms replace the ambiguity test: each contig end keeps its best-scoring dovetail, each
contained contig its best container, and a dovetail links only if it is best at both ends.

Scored by E066's `sweep.score`: raw and clean reachable copies and genomes (E065's
definition; clean pieces are at least 95% one genome), purity of multi-contig pieces.

Arms (`--arms`, comma-separated):
- `default`: the product at A = 8 (its candidates are those with edits <= int(ε8 n));
- `perfect`, `perfect-noamb`: links iff both contigs are labelled with one genome;
- `compat`, `compat-noamb`: also links an ambiguous contig to either of its two genomes;
- `perfect8`: perfect decisions restricted to the default's candidates;
- `gbm@T`, `lr@T` (probability >= T); `gbm-noamb@T` skips the ambiguity test,
  `gbm-xs@T` lets only the allowed links vote in it (no same-sample voters);
- `veto-gbm@T`, `veto-perfect`: the default's candidates and voters, links vetoed below T
  (or unless one genome);
- `noisy@F`, `noisy-xs@F`: perfect decisions plus a random share F of the wrong candidates;
- `best-gbm@T`, `best-div`: mutual best by the classifier's probability or by divergence.

Usage: python arms68.py CONTIGS LABELS_DIR CANDS_NPZ FEATURES_NPZ PROBS_NPZ OUT_JSON --arms ...
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np
from numba import set_num_threads

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))

import diagnose as D  # noqa: E402
import sweep as S  # noqa: E402

from binner import link as L  # noqa: E402

EPS8 = 0.07906558849955077  # the default's ε on Oral's real assembly (E067)


def compatible_genomes(folder: Path, names: list[str], genome_names: list[str]) -> np.ndarray:
    """Per contig its genome and, for ambiguous contigs, the two genomes that fit equally."""
    code = {g: i for i, g in enumerate(genome_names)}
    where = {c: i for i, c in enumerate(names)}
    out = np.full((len(names), 2), -1, dtype=np.int64)
    for path in sorted(folder.glob("*.labels.tsv.gz")):
        with gzip.open(path, "rt") as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                i = where.get(f[0])
                if i is None:
                    continue
                if f[2] == "labelled":
                    out[i, 0] = code[f[3]]
                elif f[2] == "ambiguous":
                    out[i, 0] = code.setdefault(f[3], len(code))
                    out[i, 1] = code.setdefault(f[6], len(code)) if f[6] else -1
    return out


def ends(pairs: np.ndarray, length: np.ndarray):
    """Dovetails' joining ends (contig * 2 + end) on both sides; containments' contained id."""
    a, b, off, rc = pairs[:, 0], pairs[:, 1], pairs[:, 2], pairs[:, 3] == 1
    la, lb = length[a], length[b]
    inside = (off >= 0) & (off + lb <= la)
    left = np.where(rc, 1, 0)
    right = 1 - left
    end_a = np.where(off > 0, 2 * a + 1, 2 * a)
    end_b = np.where(off > 0, 2 * b + left, 2 * b + right)
    return inside, end_a, end_b


def best_of(key: np.ndarray, score: np.ndarray) -> np.ndarray:
    """Per row: is it the best-scoring row of its key (ties: the first)."""
    order = np.lexsort((-score, key))
    k = key[order]
    first = np.concatenate([[True], k[1:] != k[:-1]])
    out = np.zeros(len(key), dtype=bool)
    out[order[first]] = True
    return out


def mutual_best(pairs, length, allowed, score):
    idx = np.flatnonzero(allowed)
    inside, end_a, end_b = ends(pairs[idx], length)
    s = score[idx]
    keep = np.zeros(len(idx), dtype=bool)
    ci = np.flatnonzero(inside)
    keep[ci] = best_of(pairs[idx[ci], 1], s[ci])
    di = np.flatnonzero(~inside)
    keep[di] = best_of(end_a[di], s[di]) & best_of(end_b[di], s[di])
    out = np.zeros(len(pairs), dtype=bool)
    out[idx[keep]] = True
    return out


def pieces_of(contigs, pairs, voters, links, ambiguity: bool):
    start, sample, length = contigs.start, contigs.sample, contigs.length
    idx = np.flatnonzero(voters | links)
    sub = pairs[idx]
    if ambiguity:
        first, near = L._neighbours(sub, start)
        blocked = L._ambiguous_tolerant(contigs.seq, start, first, near, EPS8, L.HANG)
        del first, near
    else:
        blocked = np.zeros((len(sample), 2), dtype=np.bool_)
    keep, _ = L._accept(sub, start, sample, blocked)
    keep &= links[idx]
    acc = sub[keep]
    inside = (acc[:, 2] >= 0) & (acc[:, 2] + length[acc[:, 1]] <= length[acc[:, 0]])
    stats = {"voters": len(idx), "allowed": int(links.sum()),
             "ambiguous_ends": int(blocked.sum())}  # fmt: skip
    return L._pieces(contigs, acc, int(inside.sum()), stats)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("contigs")
    ap.add_argument("labels")
    ap.add_argument("cands")
    ap.add_argument("features")
    ap.add_argument("probs")
    ap.add_argument("out")
    ap.add_argument("--arms", required=True)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    set_num_threads(a.threads)
    contigs = L.read_contigs(a.contigs, "C")
    sample, length = contigs.sample, contigs.length
    c = np.load(a.cands)
    rows, pairs, cross, genome = c["rows"], c["pairs"], c["cross"], c["genome"]
    f = np.load(a.features)
    y_cross = f["y"]
    div_cross = f["X"][:, [str(x) for x in f["names"]].index("divergence")]
    within = rows[:, 5] <= (EPS8 * rows[:, 4]).astype(np.int64)
    same_sample_voters = ~cross & within
    y = np.full(len(pairs), -1, dtype=np.int8)
    y[cross] = y_cross
    probs = {}
    if Path(a.probs).exists():
        p = np.load(a.probs)
        for k in ("gbm", "lr"):
            probs[k] = np.zeros(len(pairs), dtype=np.float32)
            probs[k][cross] = p[f"p_{k}"]
    div = np.full(len(pairs), np.inf, dtype=np.float32)
    div[cross] = div_cross
    out_path = Path(a.out)
    out = json.loads(out_path.read_text()) if out_path.exists() else {}
    if "none" not in out:
        out["none"] = D.reachable(length.astype(np.int64), genome, sample, length)
    comp = None
    for arm in a.arms.split(","):
        t0 = time.time()
        name, _, thr = arm.partition("@")
        amb = not name.endswith("-noamb")
        only_links = name.endswith("-xs")  # only the allowed links vote in the ambiguity test
        base = name.removesuffix("-noamb").removesuffix("-xs")
        if base == "default":
            links, voters = cross & within, within
        elif base in ("perfect", "perfect8"):
            links = cross & (y == 1) & (within if base == "perfect8" else True)
            voters = links | same_sample_voters
        elif base == "compat":
            if comp is None:
                _, gnames, _ = D.read_labels(Path(a.labels), contigs.names)
                comp = compatible_genomes(Path(a.labels), contigs.names, gnames)
            ca, cb = comp[pairs[:, 0]], comp[pairs[:, 1]]
            hit = np.zeros(len(pairs), dtype=bool)
            for i in range(2):
                for j in range(2):
                    hit |= (ca[:, i] >= 0) & (ca[:, i] == cb[:, j])
            links = cross & hit
            voters = links | same_sample_voters
        elif base == "noisy":  # perfect decisions plus a random share of the wrong candidates
            u = np.random.default_rng(0).random(len(pairs))
            links = cross & ((y == 1) | ((y == 0) & (u < float(thr))))
            voters = links | same_sample_voters
        elif base in ("veto-gbm", "veto-perfect"):  # the default, minus vetoed links
            ok = (probs["gbm"] >= float(thr)) if base == "veto-gbm" else (y == 1)
            links, voters = cross & within & ok, within
        elif base in ("gbm", "lr"):
            links = cross & (probs[base] >= float(thr))
            voters = links | same_sample_voters
        elif base == "best-gbm":
            links = mutual_best(pairs, length, cross & (probs["gbm"] >= float(thr)), probs["gbm"])
            voters, amb = links, False
        elif base == "best-div":
            links = mutual_best(pairs, length, cross & within, -div)
            voters, amb = links, False
        else:
            raise SystemExit(f"unknown arm {arm}")
        if only_links:
            voters = links
        pieces = pieces_of(contigs, pairs, voters, links, amb)
        row = {"seconds": round(time.time() - t0, 1), "linker": pieces.stats}
        row.update(S.score(pieces, genome, sample, length))
        lab = links & (y >= 0)
        row["allowed_labelled_same_share"] = round(float((y[lab] == 1).mean()), 4) if lab.any() else None
        out[arm] = row
        print(json.dumps({"arm": arm, "seconds": row["seconds"], "links": pieces.stats["links"],
                          "purity": row["purity"], "raw": row["raw"]["genomes"],
                          "clean": row["clean"], "same_share": row["allowed_labelled_same_share"]}),
              flush=True)  # fmt: skip
        out_path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
