"""E052 results tables and the reading rule, from the run log only.

For each sealed test site: the E052 runs (labels `E052-v0`, `E052-semibin2`,
`E052-vamb`, `E052-metabat2`, `E052-oracle`) with NC on all contigs and at
>= 2 kb, NC genome-sample pairs, NC on multi-contig and fragment-required
genomes, MQ, assigned fraction, purity, wall time and peak memory. Then the sums
over the two test sites against the sums over the three multi-split dev sites
(E051 for v0, E047 and E046 for tier 1), and the note's reading rule: the sanity
checks, then whether v0's lead over SemiBin2 holds, shrinks or fails.

Peak memory: v0's main process (binner stats); for a baseline, the harness's
largest child, which on Linux can include memory inherited at the fork (E051),
so the machine's memory log is the better number.

Usage: pixi run python experiments/E052-m2-milestone/summary.py
"""

from __future__ import annotations

from binbench.runlog import read_runs

SITES = ("cami2-airways", "cami2-urogenital")
METHODS = {"E052-v0": "v0", "E052-semibin2": "SemiBin2", "E052-vamb": "VAMB",
           "E052-metabat2": "MetaBAT2", "E052-oracle": "ceiling"}  # fmt: skip
DEV = {  # the multi-split dev sites: E051 (v0) and E047 / E046 (tier 1)
    "v0": ("20261203T161907Z-62548f", "20261203T144742Z-d165f6", "20261203T151254Z-9bbd47"),
    "SemiBin2": ("20261130T070744Z-2ea7ca", "20261130T120351Z-ddeff6", "20261130T120413Z-0656dd"),
    "VAMB": ("20261129T153917Z-faf99f", "20261130T041644Z-114207", "20261130T054737Z-4361ea"),
    "MetaBAT2": ("20261129T142728Z-3bab50", "20261130T042405Z-30b16d", "20261130T061137Z-7b58bd"),
    "ceiling": ("20261129T002837Z-c62e7f", "20261129T002740Z-e2f308", "20261129T002757Z-cbed33"),
}
PUBLISHED = {  # (method, site, universe): count, labelled in benchmarks.md
    ("SemiBin2", "cami2-airways", "all"): 96,  # SemiBin2 2023, Fig. 2a (read from bars)
    ("SemiBin2", "cami2-urogenital", "all"): 108,  # SemiBin2 2023, Fig. 2a
    ("SemiBin2", "cami2-urogenital", "2kb"): 128,  # TaxVAMB 2026, Fig. 2b
    ("VAMB", "cami2-urogenital", "2kb"): 124,  # TaxVAMB 2026, Fig. 2b
}
KEYS = ("nc", "nc2k", "pairs", "multi", "frag", "mq")


def numbers(r: dict) -> dict:
    m, s2 = r["metrics"], r["metrics_secondary"]
    return {
        "nc": m["nc"],
        "nc2k": s2["nc"],
        "pairs": m["nc_genome_sample_pairs"],
        "multi": m["nc_multi_contig"],
        "frag": m["nc_fragment_required"],
        "mq": m["mq"],
    }


def wall_and_peak(r: dict) -> tuple[float | None, float | None]:
    stats = r.get("binner_stats")
    if stats:
        peak = max(max(v.values()) for v in stats["peak_memory_mb"].values()) / 1e3
        return sum(stats["seconds"].values()) / 60, peak
    tool = r.get("tool") or {}
    wall = tool.get("wall_seconds")
    return (None if wall is None else wall / 60), tool.get("peak_rss_gb")


def main() -> None:
    runs = read_runs()
    by_id = {r["run_id"]: r for r in runs}
    latest = {}
    for r in runs:
        if r.get("label") in METHODS and r["dataset"] in SITES and r.get("milestone"):
            latest[(r["dataset"], METHODS[r["label"]])] = r

    print("| Site | Method | NC | NC ≥ 2 kb | NC pairs | NC multi | NC frag | MQ | Assigned "
          "| Purity | Wall (min) | Peak (GB) | Run |")  # fmt: skip
    print("| --- | --- |" + " ---: |" * 10 + " --- |")
    test: dict[str, dict[str, int]] = {}
    for site in SITES:
        for name in METHODS.values():
            r = latest.get((site, name))
            if r is None:
                continue
            n, m = numbers(r), r["metrics"]
            t = test.setdefault(name, dict.fromkeys(KEYS, 0) | {"sites": 0})
            for k in KEYS:
                t[k] += n[k]
            t["sites"] += 1
            wall, peak = wall_and_peak(r)
            print(
                f"| {site.removeprefix('cami2-')} | {name} | {n['nc']} | {n['nc2k']} | "
                f"{n['pairs']} | {n['multi']} | {n['frag']} / {m['genomes_fragment_required']} | "
                f"{n['mq']} | {m['assigned_fraction']:.1%} | {m['bp_weighted_purity']:.1%} | "
                f"{'' if wall is None else f'{wall:.0f}'} | "
                f"{'' if peak is None else f'{peak:.1f}'} | `{r['run_id']}` |"
            )

    print("\n| Method | Test NC | ≥ 2 kb | pairs | frag | MQ "
          "| Dev NC | ≥ 2 kb | pairs | frag | MQ |")  # fmt: skip
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    dev = {}
    for name, ids in DEV.items():
        dev[name] = {k: sum(numbers(by_id[i])[k] for i in ids) for k in KEYS}
        t = test.get(name, {})
        cells = [str(t[k]) if t.get("sites") == len(SITES) else "" for k in KEYS if k != "multi"]
        dcells = [str(dev[name][k]) for k in KEYS if k != "multi"]
        print(f"| {name} | {' | '.join(cells)} | {' | '.join(dcells)} |")

    if not all((s, n) in latest for s in SITES for n in METHODS.values()):
        print("\nReading rule: waiting for every method on every site.")
        return
    print("\nReading rule")
    print("1. sanity:")
    for site in SITES:
        ceiling = numbers(latest[(site, "ceiling")])
        for name in ("v0", "SemiBin2", "VAMB", "MetaBAT2"):
            n = numbers(latest[(site, name)])
            over = [k for k in ("nc", "nc2k", "pairs") if n[k] > ceiling[k]]
            verdict = f"OVER CEILING {over}" if over else "within the ceiling"
            print(f"   {site} {name}: {verdict}")
        mb = numbers(latest[(site, "MetaBAT2")])["nc2k"]
        for name in ("SemiBin2", "VAMB"):
            nc2k = numbers(latest[(site, name)])["nc2k"]
            print(f"   {site} {name} {nc2k} vs MetaBAT2 {mb} at >= 2 kb: "
                  f"{'ok' if nc2k > mb else 'CHECK'}")  # fmt: skip
    for (name, site, universe), published in PUBLISHED.items():
        ours = numbers(latest[(site, name)])["nc" if universe == "all" else "nc2k"]
        ratio = ours / published
        print(f"   {name} {site} ({universe}): {ours} vs published {published} "
              f"({ratio:.0%}): {'ok' if 0.7 <= ratio <= 1.3 else 'CHECK'}")  # fmt: skip
    v0, sb = test["v0"], test["SemiBin2"]
    lead = v0["nc"] / sb["nc"]
    dev_lead = dev["v0"]["nc"] / dev["SemiBin2"]["nc"]
    holds = v0["nc"] > sb["nc"] and v0["frag"] >= sb["frag"]
    verdict = "fails" if not holds else ("shrinks" if lead < 1.10 else "holds")
    print(f"2-4. v0 {v0['nc']} vs SemiBin2 {sb['nc']} NC ({lead:.0%}; dev {dev_lead:.0%}), "
          f"fragment-required {v0['frag']} vs {sb['frag']} -> the lead {verdict}")  # fmt: skip


if __name__ == "__main__":
    main()
