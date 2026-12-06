"""E059 side check: what could recruiting contigs below v0's 1 kb floor into its bins add?

Truth is used here only, on dev sites. Nothing in this folder feeds `src/binner`.

Step 2 found that raw features fail mostly between strains of one species, and that most
short contigs belong to genome copies that are not reachable at v0's 1 kb floor (too much
of them is in shorter contigs). This measures the ceiling of a recruitment step, which
would add contigs of [floor, 1 kb) to v0's finished bins:
- for each bin of E058's beside run (the working depth), its majority genome (by bp,
  truth) in its sample;
- every unbinned contig of that genome copy with length in [floor, 1,000) joins the bin
  (perfect recruitment); a genome copy split over several bins gives its contigs to its
  largest bin;
- the bins are scored with the harness's evaluator (E054's `headroom.score`, all contigs
  and >= 2 kb universes).
Floors: 900, 800, 700, 500, and every contig (0). A wider version (`<floor>+all-unbinned`,
floors 1,000, 500 and 0) also recruits unbinned contigs of 1 kb and more, which v0 binned
into candidates but its selection left out.

Usage: pixi run python experiments/E059-learned-representation/recruit_oracle.py
Output: recruit-oracle.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict

from binbench.datasets import load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.io import read_bins
from common import HERE, LABEL, SITES, d51, hr

FLOORS = (900, 800, 700, 500, 0)
WIDE = (1000, 500, 0)  # also unbinned contigs >= 1 kb (v0's eligible contigs selection left out)


def main() -> None:
    out = {}
    for site in SITES:
        ds = load_registry()[site]
        run = d51.Run(d51.latest(site, LABEL))
        truth = load_truth(ds.path("truth"))
        bins = read_bins(run.dir / "bins.tsv")
        base, _ = hr.score(bins, truth, ds.protocol)
        sample_of = lambda c: c.split(d51.SEPARATOR, 1)[0]  # noqa: E731
        # Majority genome copy of each bin, and each copy's largest bin.
        bp = defaultdict(Counter)
        for c, b in bins.items():
            g = truth.contig_genome.get(c, UNKNOWN_GENOME)
            if g != UNKNOWN_GENOME:
                bp[b][g] += truth.contig_length[c]
        best_bin: dict[tuple, tuple] = {}
        members = defaultdict(list)
        for c, b in bins.items():
            members[b].append(c)
        for b, counts in bp.items():
            g, n = counts.most_common(1)[0]
            copy = (sample_of(members[b][0]), g)
            if copy not in best_bin or n > best_bin[copy][1]:
                best_bin[copy] = (b, n)
        site_out = {"run": run.record["run_id"], "base": base}
        for floor, ceiling in [(f, 1000) for f in FLOORS] + [(f, 10**12) for f in WIDE]:
            extra = {}
            for c, g in truth.contig_genome.items():
                if g == UNKNOWN_GENOME or c in bins:
                    continue
                if not floor <= truth.contig_length[c] < ceiling:
                    continue
                target = best_bin.get((sample_of(c), g))
                if target:
                    extra[c] = target[0]
            numbers, _ = hr.score(bins | extra, truth, ds.protocol)
            name = str(floor) if ceiling == 1000 else f"{floor}+all-unbinned"
            site_out[name] = numbers | {"recruited_contigs": len(extra),
                                              "recruited_bp": sum(truth.contig_length[c]
                                                                  for c in extra)}  # fmt: skip
            print(site, name, {k: v for k, v in site_out[name].items()
                                if k in ("nc", "nc_2kb", "mq", "recruited_contigs")},
                  "base", base["nc"], flush=True)  # fmt: skip
        out[site] = site_out
    (HERE / "recruit-oracle.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
