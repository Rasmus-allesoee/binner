"""E058: a side-by-side depth table, the card's columns then another table's, for diagnostics.

Both tables must list the same contigs in the same order with the same samples. The other
table's columns are renamed `<sample>_<SUFFIX>`; values are copied as printed.

Usage: python beside.py CARD_DEPTH OTHER.tsv[.gz] OUT.tsv.gz SUFFIX
"""

from __future__ import annotations

import gzip
import sys
from pathlib import Path


def lines(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        yield from fh


def main() -> None:
    card, other, out, suffix = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]
    a, b = lines(card), lines(other)
    head_a = next(a).rstrip("\n").split("\t")
    head_b = next(b).rstrip("\n").split("\t")
    if head_a[1:] != head_b[1:]:
        raise SystemExit("the tables have different samples")
    n = 0
    with gzip.open(out, "wt", compresslevel=6) as fh:
        fh.write("\t".join(head_a + [f"{s}_{suffix}" for s in head_b[1:]]) + "\n")
        for la, lb in zip(a, b, strict=True):
            ra, rb = la.rstrip("\n").split("\t"), lb.rstrip("\n").split("\t")
            if ra[0] != rb[0]:
                raise SystemExit(f"row {n}: {ra[0]} != {rb[0]}")
            fh.write("\t".join(ra + rb[1:]) + "\n")
            n += 1
    print(f"{out}: {n} contigs, {2 * (len(head_a) - 1)} columns")


if __name__ == "__main__":
    main()
