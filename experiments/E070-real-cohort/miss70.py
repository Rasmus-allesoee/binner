"""E070: where the default loses the genomes another binning recovers (no truth, CheckM2 only).

Usage: python miss70.py CONTIGS OUT_JSON REF=BINS=METRICS OTHER=BINS=METRICS [...]

REF is the default's run, each OTHER another binning of the same assembly (SemiBin2, the
default without the pooled pass, the genus split); BINS its bins.tsv and METRICS its CheckM2
metrics.json. Bins are split by sample (separator "C"), as CheckM2 scored them, so every
comparison is within one sample's contigs.

For every NC bin b of OTHER (CheckM2: completeness > 90, contamination < 5), the REF bins of
the same sample that hold its bp decide what REF did with that genome:
- *shared*: one REF bin holds more than half of b's bp and is NC itself;
- *contaminated*: one REF bin holds more than half of b's bp and has completeness > 90 but
  contamination >= 5 (REF merged the genome with other sequence: cleaning would recover it);
- *incomplete*: one REF bin holds more than half of b's bp, contamination < 5, completeness
  <= 90 (REF left part of the genome out: completion would recover it);
- *both*: one REF bin holds more than half, completeness <= 90 and contamination >= 5;
- *small*: the REF bin holding more than half is under the scoring floor (200 kb);
- *scattered*: no REF bin holds more than half of b's bp, and at most half is unbinned
  (REF split it);
- *unbinned*: more than half of b's bp is in no REF bin (eligibility or recruitment).
For the contaminated and both kinds, the REF bin's other bp (not in b) and how much of it
OTHER puts in a single other bin (REF merged two genomes that OTHER separates) are recorded.
The same is reported in reverse (REF's NC bins that OTHER loses) as context.
"""

from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict

from binbench.metrics import split_by_sample
from binner.io import read_bins, read_fasta

SEP = "C"


def load(arm: str) -> tuple[str, dict[str, str], dict[str, dict]]:
    label, bins, metrics = arm.split("=")
    binning = split_by_sample(read_bins(bins), SEP)
    with open(metrics) as fh:
        rows = {r["bin"]: r for r in json.load(fh)["rows"]}
    return label, binning, rows


def members(binning: dict[str, str]) -> dict[str, list[str]]:
    out: dict[str, list[str]] = defaultdict(list)
    for contig, b in binning.items():
        out[b].append(contig)
    return out


def status(row: dict | None) -> str:
    if row is None:
        return "small"
    c, k = row["completeness"], row["contamination"]
    if row["nc"]:
        return "nc"
    if c > 90:
        return "contaminated"
    return "incomplete" if k < 5 else "both"


def compare(length, ref, other) -> dict:
    """OTHER's NC bins, classified by what REF did with their bp."""
    _, ref_bins, ref_rows = ref
    _, oth_bins, oth_rows = other
    ref_members, oth_members = members(ref_bins), members(oth_bins)
    rows, kinds, bp_by_kind = [], Counter(), Counter()
    for b, row in oth_rows.items():
        if not row["nc"]:
            continue
        contigs = oth_members[b]
        total = sum(length[c] for c in contigs)
        held: Counter = Counter()
        unbinned = 0
        for c in contigs:
            r = ref_bins.get(c)
            if r is None:
                unbinned += length[c]
            else:
                held[r] += length[c]
        top, top_bp = held.most_common(1)[0] if held else (None, 0)
        rec = {"bin": b, "sample": row["sample"], "bp": total, "completeness": row["completeness"],
               "contamination": row["contamination"], "ref_bin": top,
               "ref_share": round(top_bp / total, 4), "unbinned_share": round(unbinned / total, 4),
               "ref_bins_touched": len(held)}  # fmt: skip
        if top is not None and top_bp * 2 > total:
            r_row = ref_rows.get(top)
            kind = "shared" if status(r_row) == "nc" else status(r_row)
            if r_row is not None:
                rec["ref_completeness"] = r_row["completeness"]
                rec["ref_contamination"] = r_row["contamination"]
            ref_total = sum(length[c] for c in ref_members[top])
            rec["ref_bp"] = ref_total
            if kind in ("contaminated", "both"):
                extra = [c for c in ref_members[top] if oth_bins.get(c) != b]
                extra_bp = sum(length[c] for c in extra)
                by_bin: Counter = Counter()
                for c in extra:
                    o = oth_bins.get(c)
                    if o is not None:
                        by_bin[o] += length[c]
                big, big_bp = by_bin.most_common(1)[0] if by_bin else (None, 0)
                rec["ref_extra_bp"] = extra_bp
                rec["extra_in_one_other_bin_bp"] = big_bp
                rec["extra_other_bin"] = big
                rec["extra_other_bin_status"] = status(oth_rows.get(big)) if big else None
        elif unbinned * 2 > total:
            kind = "unbinned"
        else:
            kind = "scattered"
        rec["kind"] = kind
        kinds[kind] += 1
        bp_by_kind[kind] += total
        rows.append(rec)
    return {"kinds": dict(kinds), "bp_by_kind": dict(bp_by_kind), "rows": rows}


def main(contigs: str, out: str, ref_arm: str, *others: str) -> None:
    ref = load(ref_arm)
    arms = [load(a) for a in others]
    wanted = set(ref[1])
    for a in arms:
        wanted |= set(a[1])
    length = {name: len(seq) for name, seq in read_fasta(contigs) if name in wanted}
    result = {"ref": ref[0], "arms": {}}
    for arm in arms:
        fwd = compare(length, ref, arm)
        rev = compare(length, arm, ref)
        result["arms"][arm[0]] = {"other_nc_in_ref": fwd, "ref_nc_in_other": rev}
        print(f"{arm[0]}: its NC bins in {ref[0]}: {fwd['kinds']}")
        print(f"  {ref[0]}'s NC bins in {arm[0]}: {rev['kinds']}")
        merged = [r for r in fwd["rows"] if r["kind"] in ("contaminated", "both")]
        if merged:
            sep = sum(r.get("extra_in_one_other_bin_bp", 0) * 2 >= r["ref_extra_bp"]
                      for r in merged)  # fmt: skip
            print(f"  of {len(merged)} contaminated in {ref[0]}: {sep} have most of the extra bp "
                  f"in one other {arm[0]} bin")  # fmt: skip
    with open(out, "w") as fh:
        json.dump(result, fh, indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
