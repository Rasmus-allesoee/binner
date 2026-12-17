"""E066: NC and "real" counts of binnings of a real-assembly site (truth).

E065's `gains.py` counts an NC genome as *real* when a recovered copy holds at least 90% of
the genome. On gold-standard contigs a copy (one genome in one sample) holds what the
sample's reads cover, estimated from the copy's contig sizes (Lander and Waterman; E065's
`common65.copies`). Real assemblies lose more, so this tool takes the genome's length from
the gold-standard site and measures each real copy against it:

- L(genome): the gold-standard copy with the highest covered share, its bp / that share;
- `nc_real`: NC genomes with a recovered copy whose labelled real bp is at least 0.9 L
  (on gold-standard contigs this is E065's count up to the length estimate);
- `nc_seq`: NC genomes with a recovered copy whose sample's reads cover at least 90% of the
  genome (E065's `nc_real` exactly, on the gold-standard copies of the same samples);
- `nc_pooled`: NC genomes whose recovered copies, put together over the samples, hold 90%
  (shares min(1, bp / L) combined as 1 - prod(1 - share)).
NC itself comes from the harness's evaluator and is checked against the copies found here.

Usage: python gains66.py REAL_DATASET GSA_DATASET NAME=BINS [NAME=BINS ...]
The first binning is the base: genomes won and lost are counted against it.
Writes gains66-REAL_DATASET.json beside this file (merged with earlier arms).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "experiments" / "E065-short-contig-bins"))
import common65 as C  # noqa: E402

from binbench.datasets import load_registry  # noqa: E402
from binbench.metrics import evaluate_universes, summary  # noqa: E402
from binbench.truth import load_truth  # noqa: E402
from binner.io import read_bins  # noqa: E402


class Copies:
    """A site's contigs by copy, from its truth file alone."""

    def __init__(self, name: str, genomes: dict[str, int] | None = None):
        self.ds = load_registry()[name]
        ids, gen, length = [], [], []
        with open(self.ds.path("truth")) as fh:
            if fh.readline().rstrip("\n").split("\t") != ["contig_id", "genome_id", "length"]:
                raise ValueError(f"{name}: unexpected truth header")
            for line in fh:
                c, g, n = line.rstrip("\n").split("\t")
                ids.append(c)
                gen.append(g)
                length.append(int(n))
        self.names = genomes if genomes is not None else {}
        self.ids, self.length = ids, np.array(length, dtype=np.int64)
        self.genome = np.array(
            [self.names.setdefault(g, len(self.names)) if g else -1 for g in gen]
        )
        samples: dict[str, int] = {}
        self.sample = np.array([samples.setdefault(c.split(C.SEPARATOR, 1)[0], len(samples))
                                for c in ids])  # fmt: skip
        self.samples = list(samples)
        self.key = np.where(self.genome >= 0, self.sample * 10**6 + self.genome, -1)

    def sizes(self) -> tuple[dict, dict]:
        """bp and number of contigs per (sample name, genome index)."""
        ok = self.key >= 0
        keys, inv = np.unique(self.key[ok], return_inverse=True)
        bp = np.bincount(inv, self.length[ok].astype(np.float64))
        n = np.bincount(inv)
        out_bp, out_n = {}, {}
        for k, b, m in zip(keys.tolist(), bp.tolist(), n.tolist(), strict=True):
            s, g = divmod(k, 10**6)
            out_bp[(self.samples[s], g)], out_n[(self.samples[s], g)] = b, m
        return out_bp, out_n


def genome_lengths(gsa: Copies) -> tuple[dict, dict]:
    """L per genome and the covered share per (sample, genome), from gold-standard copies."""
    bp, n = gsa.sizes()
    keys = list(bp)
    size = np.array([bp[k] for k in keys])
    a = C.fragment_coverage(size / np.array([n[k] for k in keys]))
    covered = 1 - np.exp(-a)
    share = dict(zip(keys, covered.tolist(), strict=True))
    best: dict[int, tuple[float, float]] = {}
    for (_, g), s, c in zip(keys, size.tolist(), covered.tolist(), strict=True):
        if c > best.get(g, (-1.0, 0.0))[0]:
            best[g] = (c, s)
    length = {g: s / c if c > 0 else s for g, (c, s) in best.items()}
    return length, share


def score(real: Copies, truth, bins: dict, length: dict, share: dict) -> tuple[dict, dict]:
    proto = real.ds.protocol
    head, second = evaluate_universes(
        bins, truth, min_bin_bp=proto["min_bin_bp"], split_separator=C.SEPARATOR,
        min_contig_bp=proto.get("min_contig_bp", 0),
        secondary_min_contig_bp=proto.get("secondary_min_contig_bp"))  # fmt: skip
    h, h2 = summary(head), summary(second)
    codes: dict[tuple, int] = {}  # a bin is split by sample, as the harness does
    b = np.array([codes.setdefault((bins[c], s), len(codes)) if c in bins else -1
                  for c, s in zip(real.ids, real.sample.tolist(), strict=True)])  # fmt: skip
    use = b >= 0
    n = real.length[use].astype(np.float64)
    tot = np.bincount(b[use], n, len(codes))
    copy_bp, _ = real.sizes()
    pair = np.where(real.key[use] >= 0, b[use].astype(np.int64) * 10**12 + real.key[use], -1)
    keys, inv = np.unique(pair, return_inverse=True)
    bp = np.bincount(inv, n)
    nc: dict[int, list] = {}  # genome -> its NC copies' (sample, real bp)
    for key, x in zip(keys.tolist(), bp.tolist(), strict=True):
        if key < 0:
            continue
        j, k = divmod(key, 10**12)
        s, g = divmod(k, 10**6)
        size = copy_bp[(real.samples[s], g)]
        if x > 0.9 * size and x > 0.95 * tot[j] and tot[j] >= proto["min_bin_bp"]:
            nc.setdefault(g, []).append((real.samples[s], size))
    if len(nc) != h["nc"]:
        raise SystemExit(f"NC {len(nc)} here, {h['nc']} from the harness")
    real_g = {g for g, cs in nc.items() if any(sz >= 0.9 * length[g] for _, sz in cs)}
    seq_g = {g for g, cs in nc.items() if any(share.get((s, g), 0) >= 0.9 for s, _ in cs)}
    pooled_g = {g for g, cs in nc.items()
                if 1 - np.prod([1 - min(1.0, sz / length[g]) for _, sz in cs]) >= 0.9}  # fmt: skip
    out = {"nc": h["nc"], "nc_2kb": h2["nc"], "mq": h["mq"],
           "purity": round(h["bp_weighted_purity"], 4),
           "assigned": round(h["assigned_fraction"], 4),
           "nc_real": len(real_g), "nc_seq": len(seq_g), "nc_pooled": len(pooled_g),
           "nc_copies": sum(len(cs) for cs in nc.values())}  # fmt: skip
    return out, {"nc": set(nc), "real": real_g, "seq": seq_g}


def main(real_name: str, gsa_name: str, *arms: str) -> None:
    gsa = Copies(gsa_name)
    length, share = genome_lengths(gsa)
    real = Copies(real_name, genomes=dict(gsa.names))
    if len(real.names) != len(gsa.names):
        raise SystemExit("the real assembly names genomes the gold standard does not")
    truth = load_truth(real.ds.path("truth"))
    path = HERE / f"gains66-{real_name}.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    out |= {"site": real_name, "gold_standard": gsa_name}
    base = None
    for arm in arms:
        name, bins_path = arm.split("=", 1)
        numbers, sets = score(real, truth, read_bins(bins_path), length, share)
        if base is None:
            base = (name, sets)
        else:
            numbers["vs"] = base[0]
            for k in ("nc", "real", "seq"):
                numbers[f"won_{k}"] = len(sets[k] - base[1][k])
                numbers[f"lost_{k}"] = len(base[1][k] - sets[k])
        out.setdefault("arms", {})[name] = numbers
        print(f"{real_name} {name}: {numbers}", flush=True)
    path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
