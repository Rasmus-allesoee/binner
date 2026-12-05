"""E057: depth tables from the patched strobealign's per-sample output, checked against the card.

Each sample's `S<n>.tsv` from `strobealign --aemb --aemb-em N` (strobealign-em.patch) has
one line per reference contig, in reference order: contig, the plain --aemb abundance
(1/n split of tied reads) and the EM abundance. This script
1. checks that the plain column reproduces the card's depth table (same contigs, same
   order, values within 1e-6: per-thread sums can differ in the last printed digit when
   the thread count differs), so the EM column is the only change;
2. writes `depth-em.tsv.gz` (the card's header, EM abundances) and
   `depth-plain-em.tsv.gz` (both: the card's columns, then `<sample>_em` columns);
3. prints a JSON summary: per sample, the share of contigs whose log(1 + depth) EM moves
   by more than 0.1.

Usage: python depth_tables.py CARD_DEPTH.tsv SAMPLE_DIR OUT_DIR
(SAMPLE_DIR holds `<sample>.tsv` for every sample column of the card's table.)
"""

from __future__ import annotations

import gzip
import json
import math
import sys
from pathlib import Path


def main() -> None:
    card, sample_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(card) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        card_rows = [line.rstrip("\n").split("\t") for line in fh]
    samples = header[1:]
    plain_cols, em_cols, moved, differ = [], [], {}, {}
    for j, sample in enumerate(samples):
        plain, em = [], []
        with open(sample_dir / f"{sample}.tsv") as fh:
            for i, line in enumerate(fh):
                name, p, e = line.rstrip("\n").split("\t")
                if i >= len(card_rows) or card_rows[i][0] != name:
                    raise SystemExit(f"{sample}: contig {i} is {name}, not the card's")
                if card_rows[i][j + 1] != p:
                    differ[sample] = differ.get(sample, 0) + 1
                    if abs(float(card_rows[i][j + 1]) - float(p)) > 1e-6 * (1 + float(p)):
                        raise SystemExit(
                            f"{sample}: {name} plain depth {p} differs from the card's "
                            f"{card_rows[i][j + 1]}"
                        )
                plain.append(p)
                em.append(e)
        if len(plain) != len(card_rows):
            raise SystemExit(f"{sample}: {len(plain)} contigs, the card has {len(card_rows)}")
        plain_cols.append(plain)
        em_cols.append(em)
        changed = sum(
            abs(math.log1p(float(a)) - math.log1p(float(b))) > 0.1
            for a, b in zip(plain, em, strict=True)
        )
        moved[sample] = round(changed / len(plain), 4)
    with gzip.open(out_dir / "depth-em.tsv.gz", "wt", compresslevel=6) as fh:
        fh.write("\t".join(header) + "\n")
        for i, row in enumerate(card_rows):
            fh.write(row[0] + "\t" + "\t".join(col[i] for col in em_cols) + "\n")
    with gzip.open(out_dir / "depth-plain-em.tsv.gz", "wt", compresslevel=6) as fh:
        fh.write("\t".join(header + [f"{s}_em" for s in samples]) + "\n")
        for i, row in enumerate(card_rows):
            fh.write("\t".join(row) + "\t" + "\t".join(col[i] for col in em_cols) + "\n")
    print(json.dumps({"contigs": len(card_rows), "samples": samples,
                      "plain_reproduces_card": True, "last_digit_differences": differ,
                      "contigs_changed_by_em": moved}))  # fmt: skip


if __name__ == "__main__":
    main()
