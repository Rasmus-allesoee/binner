"""E062 diagnosis: background components that hold a genome with a selected bin (truth).

`diag_r1.py` found that on Gastrointestinal most recruitable bp >= 5 kb lie in background
components (non-selected pool candidates) whose majority genome copy also has a selected
bin: the genome was split into two clusters. Merging such a component into the bin
("fusion", QuickBin's phase 7) is a mechanism beside contig recruitment.

For each background component Q (as `recruit.components` builds them) and each selected
bin B of its sample, truth-free statistics of the pair:
- depth: Q treated as one pseudo-contig (its reads per column summed) under B's model
  (`recruit.loglik` with the NB model): the log scale t and the deviance per column;
- composition: the Jensen-Shannon divergence between Q's and B's 4-mer frequencies;
- markers: families present in both (duplicates the merge would create), and families Q
  adds to B.
Truth: Q's majority copy and purity; whether that copy has a bin and which; whether the
merge B + Q makes the copy NC when B alone is not.

Usage: pixi run python experiments/E062-recruitment/fusion_diag.py [site ...]
Output: fusion-<site>.json (one row per component: its best bin by each statistic and
the truth), and a summary on stdout.
"""

from __future__ import annotations

import json
import sys

import numpy as np

import recruit as R
from arms import col_weight
from common import HERE, SITES, best_bin, bin_majority, d51, load, score


def jsd(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Jensen-Shannon divergence between rows of p (n, k) and a vector q (k)."""
    mix = 0.5 * (p + q)
    return 0.5 * ((p * np.log(p / mix)).sum(axis=1) + (q * np.log(q / mix)).sum(axis=1))


def main(sites) -> None:
    for site in sites:
        u = load(site)
        markers = d51.marker_counts(u.run)
        comp = R.components(u, markers)
        noise = R.fit_noise(u, comp, col_weight(u.depth.shape[1], None))
        best = best_bin(u)
        major, _ = bin_majority(u)
        n_el = int(u.eligible.sum())
        fam = np.array([np.asarray(markers[m[m < n_el]].sum(axis=0)).ravel() for m in comp.members])
        rows = []
        bins_by_sample = {s: np.flatnonzero(comp.is_bin & (comp.sample == s))
                          for s in np.unique(comp.sample)}  # fmt: skip
        freq = np.exp(comp.logp)
        for q in np.flatnonzero(~comp.is_bin):
            m = comp.members[q]
            known = u.copy[m] >= 0
            if not known.any():
                continue
            cs, inv = np.unique(u.copy[m][known], return_inverse=True)
            bp = np.bincount(inv, weights=u.lengths[m][known].astype(float))
            cq = int(cs[np.argmax(bp)])
            purity = float(bp.max() / u.lengths[m].sum())
            cand = bins_by_sample.get(comp.sample[q], np.zeros(0, dtype=int))
            if not len(cand):
                continue
            # Q as one pseudo-contig: reads summed, length summed.
            total_len = float(u.lengths[m].sum())
            n = (u.depth[m].astype(np.float64) * (u.lengths[m, None] / R.READ_LENGTH)).sum(axis=0)
            mm = comp.abund[cand] * (total_len / R.READ_LENGTH)
            t = np.log((n.sum() + 0.5) / (mm.sum(axis=1) + 0.5))
            mu = np.exp(t)[:, None] * mm + noise.delta
            _, dev = R._nb_terms(n[None, :], mu, noise.size)
            dev = dev.sum(axis=1) / len(n)
            js = jsd(freq[cand], freq[q])
            dup = ((fam[cand] > 0) & (fam[q] > 0)).sum(axis=1)
            adds = ((fam[cand] == 0) & (fam[q] > 0)).sum(axis=1)
            truth_bin = best.get(cq, -1)
            row = {"q": int(q), "bp": int(total_len), "purity": round(purity, 3),
                   "copy_has_bin": truth_bin >= 0, "n_families": int((fam[q] > 0).sum())}  # fmt: skip
            if truth_bin >= 0:
                j = np.flatnonzero(comp.bin_index[cand] == truth_bin)[0]
                # would the merge make the copy NC?
                bm = comp.members[cand[j]]
                in_b = u.lengths[bm][u.copy[bm] == cq].sum()
                in_q = u.lengths[m][u.copy[m] == cq].sum()
                comp_b = in_b / u.copy_bp[cq]
                comp_bq = (in_b + in_q) / u.copy_bp[cq]
                cont_bq = 1 - (in_b + in_q) / (u.lengths[bm].sum() + total_len)
                row |= {"truth": {"t": round(float(t[j]), 3), "dev": round(float(dev[j]), 2),
                                  "jsd": round(float(js[j]), 5), "dup": int(dup[j]),
                                  "adds": int(adds[j]), "comp_b": round(float(comp_b), 3),
                                  "comp_bq": round(float(comp_bq), 3),
                                  "cont_bq": round(float(cont_bq), 3)}}  # fmt: skip
            for name, stat in (("by_dev", dev), ("by_jsd", js), ("by_t", np.abs(t))):
                k = int(np.argmin(stat))
                row[name] = {"bin_is_truth": bool(comp.bin_index[cand[k]] == truth_bin),
                             "t": round(float(t[k]), 3), "dev": round(float(dev[k]), 2),
                             "jsd": round(float(js[k]), 5), "dup": int(dup[k]),
                             "adds": int(adds[k])}  # fmt: skip
            rows.append(row)
        # Oracle: merge every component whose majority copy has a bin into that bin.
        extra = {}
        for r in rows:
            if r["copy_has_bin"]:
                q = r["q"]
                m = comp.members[q]
                known = u.copy[m] >= 0
                cs, inv = np.unique(u.copy[m][known], return_inverse=True)
                cq = int(cs[np.argmax(np.bincount(inv, weights=u.lengths[m][known].astype(float)))])
                for i in m:
                    extra[int(i)] = best[cq]
        base, _ = score(u, u.binning())
        fused, _ = score(u, u.binning(extra))
        print(f"{site}: oracle fusion NC {base['nc']} -> {fused['nc']} (MQ {base['mq']} -> "
              f"{fused['mq']}, purity {base['purity']} -> {fused['purity']})", flush=True)
        rows.append({"oracle": {"base": base, "fused": fused}})
        (HERE / f"fusion-{site}.json").write_text(json.dumps(rows) + "\n")
        rows_c = [r for r in rows if "bp" in r]
        bp = np.array([r["bp"] for r in rows_c])
        has = np.array([r["copy_has_bin"] for r in rows_c])
        pur = np.array([r["purity"] for r in rows_c])
        nc_gain = [r for r in rows_c if r.get("truth") and r["truth"]["comp_b"] <= 0.9
                   and r["truth"]["comp_bq"] > 0.9 and r["truth"]["cont_bq"] < 0.05]  # fmt: skip
        print(f"{site}: {len(rows_c)} background components, {bp.sum() / 1e6:.0f} Mb; "
              f"copy has a bin: {has.sum()} ({bp[has].sum() / 1e6:.0f} Mb, median purity "
              f"{np.median(pur[has]) if has.any() else 0:.2f}); merges that would make NC: "
              f"{len(nc_gain)}", flush=True)  # fmt: skip
        for r in nc_gain[:15]:
            print("  ", r["bp"], r["purity"], r["truth"], "dev-best right:",
                  r["by_dev"]["bin_is_truth"], "jsd-best right:", r["by_jsd"]["bin_is_truth"])


if __name__ == "__main__":
    main(sys.argv[1:] or SITES)
