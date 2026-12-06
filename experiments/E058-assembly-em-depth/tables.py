"""E058: depth tables from asm-em's per-sample output, checked against the card (and E057).

Each sample's `<sample>.tsv` from `asm-em` (this folder's Rust tool) has one line per
reference contig, in reference order: contig, plain (1/n over all tied placements: the
card's depth), asm-split and asm-em, in bases per bp. `<sample>.log` holds its statistics
(one JSON line). This script
1. checks that the contigs and the plain column reproduce the card's depth table (within
   1e-6 x (1 + value), as E057's `depth_tables.py`: the card was summed by a 32-thread
   run, which can differ in the last printed digit);
2. writes to OUT_DIR `depth-asm-em.tsv.gz` (replace), `depth-card-asm-em.tsv.gz` (beside:
   the card's columns, then `<sample>_asm_em`) and `depth-asm-split.tsv.gz`, with asm-em's
   printed values unchanged;
3. with `--compare DIR` (E057's `assembly_em.py` tables, Gastrointestinal): checks that
   asm-split and asm-em equal DIR's `depth-asm-split.tsv.gz` and `depth-asm-em.tsv.gz`
   within 1e-6 x (1 + value), and that the iteration counts equal those in E057's
   `assembly-em-<site>.json`;
4. writes `tables-<site>[-LABEL].json` next to this script: per sample, asm-em's statistics
   and the share of contigs whose log(1 + depth) asm-em moves by more than 0.1 from the
   card's; and the checks' results.

Usage: python tables.py SITE SAMPLE_DIR OUT_DIR [--compare DIR] [--label LABEL]
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
from pathlib import Path

import numpy as np

from binbench.datasets import load_registry

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TOLERANCE = 1e-6


def read_table(path: Path) -> tuple[list[str], list[str], np.ndarray]:
    """Header samples, contig names and values of a depth table (plain or gzipped)."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        samples = fh.readline().rstrip("\n").split("\t")[1:]
        names, rows = [], []
        for line in fh:
            name, *values = line.rstrip("\n").split("\t")
            names.append(name)
            rows.append(values)
    return samples, names, np.array(rows, dtype=float)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    parser.add_argument("sample_dir", type=Path)
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--label", default="")
    args = parser.parse_args()
    ds = load_registry()[args.site]
    args.out_dir.mkdir(parents=True, exist_ok=True)
    samples, names, card = read_table(Path(ds.path("depth")))

    split_cols, em_cols = [], []
    out: dict = {"site": args.site, "contigs": len(names), "samples": {}}
    for j, s in enumerate(samples):
        rows = [line.rstrip("\n").split("\t")
                for line in (args.sample_dir / f"{s}.tsv").read_text().splitlines()]  # fmt: skip
        if [r[0] for r in rows] != names:
            raise SystemExit(f"{s}: the contigs differ from the card's (names or order)")
        plain = np.array([float(r[1]) for r in rows])
        rel = np.abs(plain - card[:, j]) / (1 + card[:, j])
        if rel.max() > TOLERANCE:
            i = int(rel.argmax())
            raise SystemExit(
                f"{s}: plain {plain[i]} differs from the card's {card[i, j]} ({names[i]})"
            )
        split_cols.append([r[2] for r in rows])
        em_cols.append([r[3] for r in rows])
        em = np.array([float(r[3]) for r in rows])
        stats = json.loads((args.sample_dir / f"{s}.log").read_text().strip().splitlines()[-1])
        stats["plain_differs_in_last_digit"] = int((plain != card[:, j]).sum())
        stats["contigs_moved_from_card"] = round(
            float((np.abs(np.log1p(em) - np.log1p(card[:, j])) > 0.1).mean()), 4
        )
        out["samples"][s] = stats
        print(s, stats, flush=True)
    out["plain_reproduces_card"] = True

    tables = {
        "depth-asm-em.tsv.gz": (samples, [names] + em_cols),
        "depth-asm-split.tsv.gz": (samples, [names] + split_cols),
    }

    with open(ds.path("depth")) as fh:
        fh.readline()
        card_str = [line.rstrip("\n").split("\t")[1:] for line in fh]
    for file, (header, cols) in tables.items():
        with gzip.open(args.out_dir / file, "wt", compresslevel=6) as fh:
            fh.write("\t".join(["contig", *header]) + "\n")
            for i in range(len(names)):
                fh.write("\t".join(col[i] for col in cols) + "\n")
    with gzip.open(args.out_dir / "depth-card-asm-em.tsv.gz", "wt", compresslevel=6) as fh:
        fh.write("\t".join(["contig", *samples, *(f"{s}_asm_em" for s in samples)]) + "\n")
        for i, name in enumerate(names):
            fh.write("\t".join([name, *card_str[i], *(col[i] for col in em_cols)]) + "\n")

    if args.compare:
        old_json = json.loads(
            (
                ROOT / "experiments" / "E057-strain-aware-depth" / f"assembly-em-{args.site}.json"
            ).read_text()
        )
        out["compare"] = {"dir": str(args.compare)}
        for kind, cols in (("asm-split", split_cols), ("asm-em", em_cols)):
            old_samples, old_names, old = read_table(args.compare / f"depth-{kind}.tsv.gz")
            if old_samples != samples or old_names != names:
                raise SystemExit(f"{kind}: E057's table has other samples or contigs")
            new = np.array(cols, dtype=float).T
            rel = np.abs(new - old) / (1 + np.abs(old))
            worst = float(rel.max())
            out["compare"][kind] = {"max_relative_difference": worst,
                                    "values_differing": int((new != old).sum()),
                                    "values": int(new.size)}  # fmt: skip
            print(kind, out["compare"][kind], flush=True)
            if worst > TOLERANCE:
                raise SystemExit(f"{kind}: differs from E057's table by {worst:.2e}")
        iterations = {
            s: (out["samples"][s]["iterations"], old_json["samples"][s]["asm_em_iterations"])
            for s in samples
        }
        out["compare"]["iterations_equal"] = all(a == b for a, b in iterations.values())
        print("iterations (new, E057):", iterations, flush=True)
        if not out["compare"]["iterations_equal"]:
            raise SystemExit("iteration counts differ from E057's")

    out["at_cap"] = sum(
        1
        for s in samples
        if out["samples"][s]["last_change"] >= TOLERANCE
        or math.isnan(out["samples"][s]["last_change"])
    )
    name = f"tables-{args.site}{'-' + args.label if args.label else ''}.json"
    (HERE / name).write_text(json.dumps(out, indent=1) + "\n")
    print(f"wrote {name}; samples at the iteration cap: {out['at_cap']}")


if __name__ == "__main__":
    main()
