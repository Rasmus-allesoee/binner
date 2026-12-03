"""E051 results table and decision rule, from the run log only.

For each multi-split dev site: the latest run of each E051 setting (labels
`E051-sc`, `E051-sc-noseeds`, `E051-cs`) and the tier 1 baselines (E046, E047),
with NC on all contigs and at >= 2 kb, NC genome-sample pairs, NC on
multi-contig and fragment-required genomes, MQ, assigned fraction, purity,
binner wall time and peak memory. Then the decision rule of the note:
architecture (CS only if it beats SC without seeds by more than 1%), seeds
(dropped only if SC without seeds is more than 1% ahead and no site loses more
than 2), and readiness (summed NC >= 406 and fragment-required NC >= 323).

Usage: pixi run python experiments/E051-multisplit/summary.py
"""

from __future__ import annotations

from binbench.runlog import read_runs

SITES = ("cami2-oral", "cami2-gastrointestinal", "cami2-skin")
SETTINGS = ("sc", "sc-noseeds", "cs")
BASELINES = {  # E047 (split depth) and E046 (Oral)
    "SemiBin2": {
        "cami2-oral": "20261130T070744Z-2ea7ca",
        "cami2-gastrointestinal": "20261130T120351Z-ddeff6",
        "cami2-skin": "20261130T120413Z-0656dd",
    },
    "SemiBin2, BAMs": {"cami2-oral": "20261129T165018Z-089711"},
    "VAMB": {
        "cami2-oral": "20261129T153917Z-faf99f",
        "cami2-gastrointestinal": "20261130T041644Z-114207",
        "cami2-skin": "20261130T054737Z-4361ea",
    },
    "MetaBAT2": {
        "cami2-oral": "20261129T142728Z-3bab50",
        "cami2-gastrointestinal": "20261130T042405Z-30b16d",
        "cami2-skin": "20261130T061137Z-7b58bd",
    },
}
SEMIBIN2_NC, SEMIBIN2_FRAGMENT = 451, 323


def main() -> None:
    runs = read_runs()
    by_id = {r["run_id"]: r for r in runs}
    latest = {}
    for r in runs:
        label = r.get("label") or ""
        if label.startswith("E051-") and r["dataset"] in SITES:
            latest[(r["dataset"], label.removeprefix("E051-"))] = r

    print("| Site | Method | NC | NC ≥ 2 kb | NC pairs | NC multi | NC frag | MQ | Assigned "
          "| Purity | Wall (min) | Peak memory (GB) | Run |")  # fmt: skip
    print(
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |"
    )
    totals: dict[str, dict[str, int]] = {}
    for site in SITES:
        rows = [(f"v0 {s}", latest.get((site, s))) for s in SETTINGS]
        rows += [(name, by_id.get(ids.get(site, ""))) for name, ids in BASELINES.items()]
        for name, r in rows:
            if r is None:
                continue
            m, s2 = r["metrics"], r["metrics_secondary"]
            stats = r.get("binner_stats") or {}
            wall = sum(stats.get("seconds", {}).values()) / 60 if stats else None
            peak = None
            if stats.get("peak_memory_mb"):
                peak = max(max(v.values()) for v in stats["peak_memory_mb"].values()) / 1e3
            t = totals.setdefault(name, {"nc": 0, "frag": 0, "nc2k": 0, "sites": 0})
            t["nc"] += m["nc"]
            t["frag"] += m["nc_fragment_required"]
            t["nc2k"] += s2["nc"]
            t["sites"] += 1
            print(
                f"| {site} | {name} | {m['nc']} | {s2['nc']} | {m['nc_genome_sample_pairs']} | "
                f"{m['nc_multi_contig']} | {m['nc_fragment_required']} | {m['mq']} | "
                f"{m['assigned_fraction']:.1%} | {m['bp_weighted_purity']:.1%} | "
                f"{'' if wall is None else f'{wall:.0f}'} | "
                f"{'' if peak is None else f'{peak:.1f}'} | `{r['run_id']}` |"
            )
    print("\n| Method | Sites | NC | NC ≥ 2 kb | NC fragment-required |")
    print("| --- | ---: | ---: | ---: | ---: |")
    for name, t in totals.items():
        print(f"| {name} | {t['sites']} | {t['nc']} | {t['nc2k']} | {t['frag']} |")

    def nc(setting: str) -> dict[str, int]:
        return {site: latest[(site, setting)]["metrics"]["nc"] for site in SITES
                if (site, setting) in latest}  # fmt: skip

    if not all(len(nc(s)) == len(SITES) for s in SETTINGS):
        print("\nDecision rule: waiting for every setting on every site.")
        return
    total = {s: sum(nc(s).values()) for s in SETTINGS}
    print("\nDecision rule")
    arch = "cs" if total["cs"] > 1.01 * total["sc-noseeds"] else "sc"
    print(f"1. architecture: CS {total['cs']} against SC without seeds {total['sc-noseeds']} "
          f"-> {arch.upper()}")  # fmt: skip
    chosen = arch
    if arch == "sc":
        worst = min(nc("sc-noseeds")[s] - nc("sc")[s] for s in SITES)
        drop = total["sc-noseeds"] > 1.01 * total["sc"] and worst >= -2
        chosen = "sc-noseeds" if drop else "sc"
        print(f"2. seeds: SC {total['sc']} with, {total['sc-noseeds']} without (worst site "
              f"{worst:+d}) -> {'drop' if drop else 'keep'} seeds")  # fmt: skip
    frag = sum(latest[(site, chosen)]["metrics"]["nc_fragment_required"] for site in SITES)
    ready = total[chosen] >= 0.9 * SEMIBIN2_NC and frag >= SEMIBIN2_FRAGMENT
    print(f"3. readiness ({chosen}): NC {total[chosen]} against 406 (90% of {SEMIBIN2_NC}), "
          f"fragment-required {frag} against {SEMIBIN2_FRAGMENT} -> "
          f"{'ready' if ready else 'not ready'}")  # fmt: skip


if __name__ == "__main__":
    main()
