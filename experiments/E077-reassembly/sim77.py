"""E077 speed round 1: the skip rule simulated exactly from a validation run and its pair.

Usage: python sim77.py RUN_DIR RUN_JSONL PRE_JSONL CHECKM2_CACHE_DIR [HELD_OUT_SAMPLES]
       python sim77.py --write BINNER_DIR OUT_TSV   (the variant's binning, for binbench eval)

The skip rule (written before any validation result was read): a target bin-in-sample whose
"before" score by our 107 markers is at least 96% complete and at most 2% contaminated is
not reassembled. Each unit's read selection has its own seed (seed + k) and SPAdes runs one
job per unit, so a unit's rebuilt version does not depend on which other units are rebuilt;
skipping unit u is therefore exactly "u keeps its original contigs". CheckM2 scores bins
independently, so the variant's per-bin rows are the run's rows, with each reverted unit's
row taken from the paired arm (the same run's bins before reassembly).

With --write, the variant's binning is written for `binbench eval --extra-contigs
reassembled.fna`, which logs it with a run id (the decisive numbers; the analysis mode is the
cross-check). Inputs: RUN_DIR/binner/{bins.tsv, bins-assembled.tsv, reassemble.json}; the two run-log
lines; the CheckM2 cache folder of the job (its *.tsv files). Prints the full run, the pair
and the skip variant as NC, MQ, Q, per-sample and held-out NC (sanity: the full and the
none-skipped variants must reproduce the two logged runs exactly), and the share of the
assembly work the rule skips (each unit's SPAdes seconds where recorded, else its pairs).
"""

from __future__ import annotations

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

from binbench.checkm2 import MQ, NC, bin_key, summary
from binbench.metrics import split_by_sample
from binner.io import read_bins

SKIP_COMPLETENESS, SKIP_CONTAMINATION = 96.0, 2.0  # the rule, by our markers' "before"
MIN_BIN_BP = 200_000
SEPARATOR = "C"


def members_of(path: Path) -> dict[str, list[str]]:
    out: dict[str, list[str]] = defaultdict(list)
    for contig, label in split_by_sample(read_bins(path), SEPARATOR).items():
        out[label].append(contig)
    return out


def load_cache(folder: Path) -> list[dict[str, dict]]:
    tables = []
    for path in sorted(folder.glob("*.tsv")):
        with open(path) as fh:
            tables.append({r["key"]: r for r in csv.DictReader(fh, delimiter="\t")})
    return tables


def table_for(keys: set[str], tables: list[dict[str, dict]]) -> dict[str, dict]:
    """The cache table holding a scored arm's bins: the one with the most of its keys."""
    best = max(tables, key=lambda t: len(keys & t.keys()))
    return best


def rows_of(members: dict[str, list[str]], table: dict[str, dict]) -> dict[str, dict]:
    rows = {}
    for label, contigs in members.items():
        hit = table.get(bin_key(contigs))
        if hit is None:
            continue  # below the minimum bin size: not scored in that arm
        comp, cont = float(hit["completeness"]), float(hit["contamination"])
        rows[label] = {
            "bin": label, "sample": label.rsplit("|", 1)[1], "bp": int(float(hit["genome_size"])),
            "contigs": len(contigs), "completeness": comp, "contamination": cont,
            "nc": comp > NC[0] and cont < NC[1], "mq": comp > MQ[0] and cont < MQ[1],
        }  # fmt: skip
    return rows


def report(rows: dict[str, dict], bins: int, total_bp: float) -> dict:
    return summary({"rows": list(rows.values()), "bins": bins, "total_bp": total_bp,
                    "protocol": {}})  # fmt: skip


def show(name: str, m: dict, held: list[str]) -> None:
    per = m["nc_per_sample"]
    h = f", held out {sum(per.get(s, 0) for s in held)}" if held else ""
    print(f"  {name:28s} NC {m['nc']:4d}  MQ {m['mq']:4d}  Q {m['quality_sum']:9.4f}{h}")


def skip_set(stats: dict) -> set[str]:
    """Units the rule does not reassemble: our markers' "before" >= 96% and <= 2%."""
    return {u for u, v in stats["bins"].items() if v.get("before")
            and v["before"][0] >= SKIP_COMPLETENESS and v["before"][1] <= SKIP_CONTAMINATION}  # fmt: skip


def write_variant(binner_dir: str, out: str) -> None:
    """The skip variant's binning: replaced units the rule skips get their original contigs back."""
    from binner.io import write_bins

    folder = Path(binner_dir)
    stats = json.loads((folder / "reassemble.json").read_text())
    reverted = skip_set(stats) & {u for u, v in stats["bins"].items() if v.get("replaced")}
    run, pre = read_bins(folder / "bins.tsv"), read_bins(folder / "bins-assembled.tsv")
    unit_run = split_by_sample(run, SEPARATOR)
    unit_pre = split_by_sample(pre, SEPARATOR)
    out_bins = {c: b for c, b in run.items() if unit_run[c] not in reverted}
    back = {c: b for c, b in pre.items() if unit_pre[c] in reverted}
    clash = set(out_bins) & set(back)
    assert not clash, f"{len(clash)} contigs in two units, e.g. {next(iter(clash))}"
    out_bins.update(back)
    write_bins(out, out_bins)
    print(f"skip variant: {len(reverted)} of {sum(1 for v in stats['bins'].values() if v.get('replaced'))}"
          f" replaced units reverted; {len(out_bins)} contigs binned -> {out}")  # fmt: skip


def main(run_dir: str, run_line: str, pre_line: str, cache: str, held_out: str = "") -> None:
    folder = Path(run_dir) / "binner"
    run = json.loads(Path(run_line).read_text().splitlines()[-1])
    pre = json.loads(Path(pre_line).read_text().splitlines()[-1])
    stats = json.loads((folder / "reassemble.json").read_text())
    held = held_out.split(",") if held_out else []
    m_run, m_pre = members_of(folder / "bins.tsv"), members_of(folder / "bins-assembled.tsv")
    tables = load_cache(Path(cache))
    t_run = table_for({bin_key(c) for c in m_run.values()}, tables)
    t_pre = table_for({bin_key(c) for c in m_pre.values()}, tables)
    r_run, r_pre = rows_of(m_run, t_run), rows_of(m_pre, t_pre)
    total_run = run["metrics"]["bp_scored"] / run["metrics"]["assigned_fraction"]
    total_pre = pre["metrics"]["bp_scored"] / pre["metrics"]["assigned_fraction"]

    units = stats["bins"]
    skip = skip_set(stats)
    replaced = {u for u, v in units.items() if v.get("replaced")}

    def variant(reverted: set[str]) -> dict:
        rows = {k: v for k, v in r_run.items() if k not in reverted}
        rows.update({k: v for k, v in r_pre.items() if k in reverted})
        return report(rows, len(m_run), total_run)

    full, none, skipped = variant(set()), variant(replaced), variant(skip & replaced)
    print(f"run {run['run_id']} ({run['label']}), pair {pre['run_id']} ({pre['label']})")
    print(f"  logged run:  NC {run['metrics']['nc']} MQ {run['metrics']['mq']} "
          f"Q {run['metrics']['quality_sum']};  logged pair: NC {pre['metrics']['nc']} "
          f"MQ {pre['metrics']['mq']} Q {pre['metrics']['quality_sum']}")  # fmt: skip
    for key in ("nc", "mq", "quality_sum"):
        assert abs(full[key] - run["metrics"][key]) < 1e-6, ("full", key, full[key])
        assert abs(none[key] - pre["metrics"][key]) < 1e-6, ("none", key, none[key])
    assert abs(total_run - total_pre) < 1, "the arms' assemblies differ"
    show("pair (nothing rebuilt)", none, held)
    show("full reassembly", full, held)
    show(f"skip >= {SKIP_COMPLETENESS:.0f}/<= {SKIP_CONTAMINATION:.0f} (ours)", skipped, held)

    targets = [u for u, v in units.items() if v.get("pairs", 0) > 0]
    timed = all("seconds" in units[u] for u in targets if units[u].get("before"))
    cost = "seconds" if timed else "pairs"
    work = {u: units[u].get(cost, 0) for u in targets}
    done = sum(work.values())
    saved = sum(w for u, w in work.items() if u in skip)
    print(f"  units {len(units)}, assembled {len(targets)}, replaced {len(replaced)}, "
          f"skipped by the rule {len(skip)} ({len(skip & replaced)} of them replaced)")
    print(f"  assembly work skipped ({cost}): {saved / done:.1%}"
          + (f"; {done / 3600:.1f} CPU-h in all" if timed else ""))  # fmt: skip


if __name__ == "__main__":
    if sys.argv[1] == "--write":
        write_variant(*sys.argv[2:])
    else:
        main(*sys.argv[1:])
