"""E059 side check: can a simple truth-free recruiter reach the recruitment ceiling?

Truth is used here only to score, on dev sites. The recruiter itself uses no truth.

`recruit_oracle.py` found that putting v0's unbinned eligible contigs (>= 1 kb) into the
bin of their own genome would add 69 NC on the three multi-split dev sites (580 -> 649).
This pilot asks how much a plain recruiter in v0's own feature space gets:
- per sample, each bin of E058's beside run gets a centre and a per-dimension spread
  (bp-weighted mean and standard deviation of its contigs' raw features: z-scored log
  TNF / sqrt(136), 4 x z-scored log1p working depth / sqrt(20); spreads floored at the
  sample's median spread);
- each unbinned contig's distance to a bin is the root mean squared z-score over the
  dimensions (a diagonal Mahalanobis distance); it joins its nearest bin if that
  distance is at most a threshold t (1, 1.5, 2, 3) and the nearest bin is at least 20%
  nearer than the second nearest (a margin);
- the bins are scored with the harness's evaluator, and recruited bp are checked against
  truth (precision: bp joining their own genome's best bin).

Usage: pixi run python experiments/E059-learned-representation/recruit_check.py
Output: recruit-check.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict

import numpy as np

from binbench.datasets import load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.io import read_bins
from common import HERE, SITES, d51, hr, load_site, v0_blocks

THRESHOLDS = (1.0, 1.5, 2.0, 3.0)
MARGIN = 0.8


def main() -> None:
    out = {}
    for site_name in SITES:
        site = load_site(site_name, with_classes=False)
        ds = load_registry()[site_name]
        truth = load_truth(ds.path("truth"))
        run = d51.Run(d51.latest(site_name, "E058-asm-em-beside"))
        bins = read_bins(run.dir / "bins.tsv")
        base, _ = hr.score(bins, truth, ds.protocol)
        x = np.hstack(v0_blocks(site.counts, site.depth)).astype(np.float64)
        row = {c: i for i, c in enumerate(site.ids)}
        w = site.lengths.astype(np.float64)
        members = defaultdict(list)
        for c, b in bins.items():
            if c in row:
                members[b].append(row[c])
        # Each genome copy's largest bin (truth: only to judge recruitments).
        bp = defaultdict(Counter)
        for b, rows in members.items():
            for i in rows:
                g = truth.contig_genome.get(site.ids[i], UNKNOWN_GENOME)
                if g != UNKNOWN_GENOME:
                    bp[b][g] += site.lengths[i]
        best_bin = {}
        for b, counts in bp.items():
            g, n = counts.most_common(1)[0]
            copy = (int(site.samples[members[b][0]]), g)
            if copy not in best_bin or n > best_bin[copy][1]:
                best_bin[copy] = (b, n)
        binned = np.zeros(len(site.ids), dtype=bool)
        for rows in members.values():
            binned[rows] = True
        site_out = {"run": run.record["run_id"], "base": base}
        # Per sample: distances of unbinned contigs to bin centres.
        nearest, second, choice = {}, {}, {}
        for s in np.unique(site.samples):
            names = [b for b, rows in members.items() if site.samples[rows[0]] == s]
            if not names:
                continue
            centres, spreads = [], []
            for b in names:
                r = np.array(members[b])
                mu = np.average(x[r], axis=0, weights=w[r])
                sd = np.sqrt(np.average((x[r] - mu) ** 2, axis=0, weights=w[r]))
                centres.append(mu)
                spreads.append(sd)
            centres, spreads = np.array(centres), np.array(spreads)
            spreads = np.maximum(spreads, np.median(spreads, axis=0))
            q = np.flatnonzero((site.samples == s) & ~binned)
            d = np.vstack([
                np.sqrt((((x[q[a:a + 2000], None, :] - centres[None]) / spreads[None]) ** 2)
                        .mean(axis=2))
                for a in range(0, len(q), 2000)
            ])  # fmt: skip
            order = np.argsort(d, axis=1)
            for n, i in enumerate(q):
                nearest[i] = d[n, order[n, 0]]
                second[i] = d[n, order[n, 1]] if d.shape[1] > 1 else np.inf
                choice[i] = names[order[n, 0]]
        for t in THRESHOLDS:
            extra, good, total = {}, 0, 0
            for i, dist in nearest.items():
                if dist <= t and dist <= MARGIN * second[i]:
                    c = site.ids[i]
                    extra[c] = choice[i]
                    total += site.lengths[i]
                    g = truth.contig_genome.get(c, UNKNOWN_GENOME)
                    target = best_bin.get((int(site.samples[i]), g))
                    good += site.lengths[i] if target and target[0] == choice[i] else 0
            numbers, _ = hr.score(bins | extra, truth, ds.protocol)
            site_out[str(t)] = numbers | {"recruited_contigs": len(extra),
                                          "recruited_mb": round(total / 1e6, 1),
                                          "precision_bp": round(good / max(total, 1), 4)}  # fmt: skip
            print(site_name, t, {k: v for k, v in site_out[str(t)].items()
                                 if k in ("nc", "mq", "purity", "recruited_contigs",
                                          "recruited_mb", "precision_bp")},
                  "base", base["nc"], flush=True)  # fmt: skip
        out[site_name] = site_out
    (HERE / "recruit-check.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
