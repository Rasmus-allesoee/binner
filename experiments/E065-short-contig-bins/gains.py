"""E065: which genomes a binning wins and loses against a logged base run (truth).

Scores both with the harness's evaluator. For the NC genomes won and lost: the genome's
class (its best copy's, common65) and the real coverage of the copy that was recovered.
`real` counts NC genomes with a recovered copy that holds at least 90% of the real genome.
`pooled` counts those whose recovered NC copies, put together over the samples, do (the
copies' fragment coverages add up: a genome in several shallow samples can be whole only
across them).

Usage: python gains.py SITE BASE_BINS NEW_BINS [NAME]
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common65 as C  # noqa: E402

from binbench.metrics import evaluate_universes, summary  # noqa: E402
from binbench.truth import load_truth  # noqa: E402
from binner.io import read_bins  # noqa: E402


def nc_copies(s: C.Site, truth, bins: dict) -> tuple[dict, set]:
    """The harness's headline numbers, and the NC copies by the same rule."""
    proto = s.ds.protocol
    head, second = evaluate_universes(
        bins, truth, min_bin_bp=proto["min_bin_bp"], split_separator=C.SEPARATOR,
        min_contig_bp=proto.get("min_contig_bp", 0),
        secondary_min_contig_bp=proto.get("secondary_min_contig_bp"))  # fmt: skip
    h, h2 = summary(head), summary(second)
    codes: dict[tuple, int] = {}  # a bin is split by sample, as the harness does
    b = np.array([codes.setdefault((bins[c], k), len(codes)) if c in bins else -1
                  for c, k in zip(s.ids, s.sample.tolist(), strict=True)])  # fmt: skip
    use = b >= 0
    k, n = len(s.copy_sample), s.length[use].astype(np.float64)
    tot = np.bincount(b[use], n, len(codes))
    pair = b[use] * (k + 1) + s.copy[use] + 1
    keys, inv = np.unique(pair, return_inverse=True)
    bp = np.bincount(inv, n)
    size = np.bincount(s.copy[s.copy >= 0], s.length[s.copy >= 0].astype(np.float64), k)
    copies = set()
    for key, x in zip(keys.tolist(), bp, strict=True):
        j, c = divmod(key, k + 1)
        if c and x > 0.9 * size[c - 1] and x > 0.95 * tot[j] and tot[j] >= proto["min_bin_bp"]:
            copies.add(c - 1)
    genomes = {int(s.copy_genome[c]) for c in copies}
    if len(genomes) != h["nc"]:
        raise SystemExit(f"NC {len(genomes)} here, {h['nc']} from the harness")
    return {"nc": h["nc"], "nc_2kb": h2["nc"], "mq": h["mq"],
            "purity": round(h["bp_weighted_purity"], 4),
            "assigned": round(h["assigned_fraction"], 4)}, copies  # fmt: skip


def main(site: str, base: str, new: str, name: str = "") -> None:
    s = C.load(site, sequences=False)
    cp = C.copies(s)
    truth = load_truth(s.ds.path("truth"))
    best = np.full(len(s.genome_names), 3)
    np.minimum.at(best, s.copy_genome, cp["class"])
    out = {"site": site, "name": name}
    genomes = {}
    for key, path in (("base", base), ("new", new)):
        numbers, copies = nc_copies(s, truth, read_bins(path))
        real = {int(s.copy_genome[c]) for c in copies if cp["covered"][c] >= 0.9}
        share, depth = {}, {}
        for c in copies:
            g = int(s.copy_genome[c])
            share[g] = max(share.get(g, 0.0), float(cp["covered"][c]))
            depth[g] = depth.get(g, 0.0) + float(-np.log(max(1 - cp["covered"][c], 1e-12)))
        pooled = {g: 1 - np.exp(-x) for g, x in depth.items()}
        genomes[key] = (share, pooled)
        out[key] = numbers | {"nc_real": len(real), "nc_copies": len(copies),
                              "nc_pooled": int(sum(x >= 0.9 for x in pooled.values()))}  # fmt: skip
        print(f"{site} {name or new} {key}: {out[key]}")
    for word, a, b in (("won", "new", "base"), ("lost", "base", "new")):
        got = sorted(set(genomes[a][0]) - set(genomes[b][0]))
        classes = Counter(C.CLASSES[best[g]] for g in got)
        real = sum(genomes[a][0][g] >= 0.9 for g in got)
        pooled = int(sum(genomes[a][1][g] >= 0.9 for g in got))
        out[word] = {"genomes": len(got), "real": real, "pooled": pooled, "classes": dict(classes)}
        print(
            f"  {word}: {len(got)} genomes ({real} at least 90% sequenced in one sample, "
            f"{pooled} across their recovered copies): {dict(classes)}"
        )
    path = C.HERE / f"gains-{site}-{name or Path(new).parent.name}.json"
    path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
