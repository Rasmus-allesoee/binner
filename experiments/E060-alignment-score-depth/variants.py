"""E060: build a depth variant's table for v0 from the card's depth and `binner depth`'s table.

Variants (README, "Depth variants"):
- `sam`: `binner depth`'s table as it is: the plain (1/n) column per sample, then the
  per-assembly EM column per sample (20 columns on a ten-sample site).
- `card+sam-em`: the card's columns (strobealign `--aemb`), then `binner depth`'s
  per-assembly EM columns, the layout of E058's working depth (D037).

Both tables must hold the same contigs; the output keeps the card's contig order and the
values' text as written.

Usage: python variants.py VARIANT CARD_DEPTH SAM_TABLE OUT
"""

from __future__ import annotations

import gzip
import sys


def read(path: str) -> tuple[list[str], dict[str, list[str]]]:
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = f[1:]
    return header, rows


def main() -> None:
    variant, card_path, sam_path, out_path = sys.argv[1:5]
    card_h, card = read(card_path)
    sam_h, sam = read(sam_path)
    if set(card) != set(sam):
        raise SystemExit(f"contigs differ: {len(card)} in the card, {len(sam)} in the SAM table")
    samples = card_h[1:]
    if sam_h[1:] != samples + [f"{s}_asm_em" for s in samples]:
        raise SystemExit(f"unexpected SAM table columns: {sam_h[1:4]}...")
    n = len(samples)
    opener = gzip.open if out_path.endswith(".gz") else open
    with opener(out_path, "wt") as out:
        if variant == "sam":
            out.write("\t".join(["contig_id", *sam_h[1:]]) + "\n")
            for c in card:
                out.write("\t".join([c, *sam[c]]) + "\n")
        elif variant == "card+sam-em":
            out.write("\t".join(["contig_id", *samples, *sam_h[1 + n :]]) + "\n")
            for c, values in card.items():
                out.write("\t".join([c, *values, *sam[c][n:]]) + "\n")
        else:
            raise SystemExit(f"unknown variant {variant}")
    print(f"{variant}: {len(card)} contigs, {len(samples)} samples -> {out_path}")


if __name__ == "__main__":
    main()
