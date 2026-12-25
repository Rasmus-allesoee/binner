"""E076: where the default's near-miss bins on the real cohort lose the rest of their genome.

No truth exists for the cohort, so a bin's genome is approximated by its bp-majority species
(Metabuli + GTDB R226 labels on contigs, E070) and its size by bin bp / CheckM2 completeness.
For each bin (a piece: one bin in one sample) the sample's bp carrying the bin's species is
split by where it sits: this bin, other bins (by their CheckM2 class), unbinned contigs of
at least 1 kb, 500-999 bp, and below 500 bp (no label below 500 bp, so that class is shown as
the sample's total only).

Near-miss classes (CheckM2): `incomplete` 70-90% complete with < 5% contamination,
`dirty` > 90% complete with 5-10%. For each, the script reports how much of the estimated
missing bp exists elsewhere in the sample's assembly with the bin's species label, i.e.
whether a mechanism that moves contigs could complete the bin at all, or whether the genome
was never assembled further (an assembly limit no binning can pass).

Usage: python where76.py   (cohort, the default's run 20261222T225534Z-be5ab7)
Writes where76-cohort.json beside this file.
"""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCR = ROOT / "scratch" / "e076"
RUN = ROOT / "scratch" / "e074" / "cohort"
CONTIGS = ROOT / "scratch" / "e070" / "contigs.fna.gz"
TAXA = ROOT / "scratch" / "e070" / "tax" / "metabuli-gtdb226-taxa.tsv.gz"
HELD_OUT = ("D25", "D3", "D30", "D7", "D9")


def lengths(path: Path, cache: Path) -> dict[str, int]:
    if cache.exists():
        z = np.load(cache)
        return dict(zip(z["ids"].tolist(), z["len"].tolist(), strict=True))
    ids, lens, name, n = [], [], None, 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name is not None:
                    ids.append(name)
                    lens.append(n)
                name, n = line[1:].split()[0], 0
            else:
                n += len(line) - 1
    ids.append(name)
    lens.append(n)
    np.savez(cache, ids=np.array(ids), len=np.array(lens, dtype=np.int64))
    return dict(zip(ids, lens, strict=True))


def sample_of(c: str) -> str:
    return c.split("C", 1)[0]


def qclass(cp: float, ct: float) -> str:
    if cp > 90 and ct < 5:
        return "nc"
    if cp > 90 and ct < 10:
        return "dirty"
    if 70 < cp <= 90 and ct < 5:
        return "incomplete"
    if cp > 50 and ct < 10:
        return "mq_other"
    return "low"


def main() -> None:
    SCR.mkdir(parents=True, exist_ok=True)
    ln = lengths(CONTIGS, SCR / "len-cohort.npz")
    print(f"{len(ln)} contigs", flush=True)
    sp, gn = {}, {}
    with gzip.open(TAXA, "rt") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["species"]:
                sp[row["contig_id"] if "contig_id" in row else row["contig"]] = row["species"]
            if row["genus"]:
                gn[row["contig"]] = row["genus"]
    lab_min = min(ln[c] for c in gn)
    print(f"labels: species {len(sp)}, genus {len(gn)}; shortest labelled {lab_min} bp", flush=True)
    binof = {}
    with open(RUN / "bins.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            binof[row["contig_id"]] = (row["bin_id"], sample_of(row["contig_id"]))
    q = {}
    for r in json.load(open(RUN / "metrics.json"))["rows"]:
        b, s = r["bin"].split("|")
        q[(b, s)] = (r["completeness"], r["contamination"], qclass(r["completeness"], r["contamination"]))
    # bp per (sample, species, location)
    loc_bp: dict = defaultdict(float)
    piece_sp: dict = defaultdict(Counter)
    piece_bp: Counter = Counter()
    short_total: Counter = Counter()
    for c, n in ln.items():
        s = sample_of(c)
        p = binof.get(c)
        if p is not None:
            piece_bp[p] += n
            if c in sp:
                piece_sp[p][sp[c]] += n
        if n < 500:
            short_total[s] += n
            continue
        if c not in sp:
            continue
        if p is not None:
            loc_bp[(s, sp[c], ("bin", p))] += n
        else:
            loc_bp[(s, sp[c], "unbinned_1k" if n >= 1000 else "unbinned_500")] += n
    by_ssp: dict = defaultdict(list)
    for (s, spc, loc), v in loc_bp.items():
        by_ssp[(s, spc)].append((loc, v))
    # NC pieces per species across the cohort (for the cross-sample question)
    nc_species: dict = defaultdict(set)
    major = {}
    for p, cnt in piece_sp.items():
        if not cnt:
            continue
        spc, v = cnt.most_common(1)[0]
        major[p] = (spc, v / max(1, sum(cnt.values())), sum(cnt.values()) / piece_bp[p])
        if p in q and q[p][2] == "nc":
            nc_species[spc].add(p[1])
    out = {"pieces": {}, "summary": {}}
    rows = []
    for p, (cp, ct, cls) in q.items():
        if cls not in ("incomplete", "dirty", "nc", "mq_other"):
            continue
        if p not in major:
            continue
        spc, maj_share, lab_share = major[p]
        est = piece_bp[p] / max(cp, 1) * 100
        missing = max(0.0, est - piece_bp[p])
        where = Counter()
        for loc, v in by_ssp[(p[1], spc)]:
            if loc == ("bin", p):
                where["this_bin"] += v
            elif isinstance(loc, tuple):
                oc = q.get(loc[1], (0, 0, "low"))[2]
                where[f"other_{oc}"] += v
            else:
                where[loc] += v
        other_samples_nc = sorted(nc_species.get(spc, set()) - {p[1]})
        row = {
            "piece": f"{p[0]}|{p[1]}", "class": cls, "completeness": cp, "contamination": ct,
            "bp": piece_bp[p], "species": spc, "major_share": round(maj_share, 3),
            "labelled_share": round(lab_share, 3), "est_missing_bp": round(missing),
            "where": {k: round(v) for k, v in where.items()},
            "nc_in_other_samples": len(other_samples_nc), "held_out": p[1] in HELD_OUT,
        }  # fmt: skip
        rows.append(row)
        out["pieces"][row["piece"]] = row
    for cls in ("incomplete", "dirty", "mq_other", "nc"):
        rs = [r for r in rows if r["class"] == cls]
        if not rs:
            continue
        miss = np.array([r["est_missing_bp"] for r in rs], dtype=float)
        unb1 = np.array([r["where"].get("unbinned_1k", 0) for r in rs], dtype=float)
        unb5 = np.array([r["where"].get("unbinned_500", 0) for r in rs], dtype=float)
        oth = np.array([sum(v for k, v in r["where"].items() if k.startswith("other_")) for r in rs])
        oth_low = np.array([r["where"].get("other_low", 0) + r["where"].get("other_mq_other", 0)
                            for r in rs], dtype=float)  # fmt: skip
        avail = unb1 + unb5 + oth_low
        s = {
            "pieces": len(rs),
            "median_completeness": float(np.median([r["completeness"] for r in rs])),
            "median_est_missing_kb": round(float(np.median(miss)) / 1e3, 1),
            "median_species_unbinned_1k_kb": round(float(np.median(unb1)) / 1e3, 1),
            "median_species_unbinned_500_999_kb": round(float(np.median(unb5)) / 1e3, 1),
            "median_species_in_other_bins_kb": round(float(np.median(oth)) / 1e3, 1),
            "share_avail_ge_missing (unbinned>=500 + low/mq bins)": round(float(np.mean(avail >= miss)), 3),
            "share_unbinned_ge_half_missing": round(float(np.mean(unb1 + unb5 >= 0.5 * miss)), 3),
            "share_unbinned_1k_ge_half_missing": round(float(np.mean(unb1 >= 0.5 * miss)), 3),
            "median_major_share": float(np.median([r["major_share"] for r in rs])),
            "with_nc_of_species_in_other_sample": int(sum(r["nc_in_other_samples"] > 0 for r in rs)),
        }  # fmt: skip
        out["summary"][cls] = s
        print(cls, json.dumps(s), flush=True)
    tot = Counter()
    for (s, spc, loc), v in loc_bp.items():
        tot[loc if isinstance(loc, str) else "binned"] += v
    out["sample_bp_by_location_labelled"] = {k: round(v) for k, v in tot.items()}
    out["sample_bp_below_500"] = sum(short_total.values())
    print(json.dumps(out["sample_bp_by_location_labelled"]), flush=True)
    (HERE / "where76-cohort.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
