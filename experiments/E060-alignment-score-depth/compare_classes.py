"""E060 gate: one site's SAM classes (binner depth) against E057's `--aemb` classes, per sample.

Truth (contig -> genome) is used here only, to count genomes per tie set. Nothing in this
folder feeds `src/binner`.

Per sample, over the classes of each source (bases = mate-1 + mate-2 bases):
- bases, the share placed once, the mean tie size, genomes and assemblies per tie set
  (means weighted by bases);
- the share of each source's bases in classes the other source has too (same placements);
- how often the mapper's cap binds (SAM: templates with at least CAP kept placements);
- the depths: SAM's plain column against the card's (`depth.tsv`), SAM's asm-em against
  E058's (`depth-card-asm-em.tsv.gz`), on contigs >= 1 kb: the share moved by more than
  0.1 in log(1 + depth), and the Pearson correlation of log(1 + depth).

Usage: python compare_classes.py SITE SAM_DIR AEMB_DIR [--cap 100] [--samples S ...] [--out F]
  SAM_DIR holds <sample>.classes.tsv.gz, <sample>.json and <sample>.depth.tsv.gz;
  AEMB_DIR holds E057's <sample>.classes.tsv.gz.
Output: compare-classes-<site>.json next to this script.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np

from binbench.datasets import load_registry
from binner.depth import assembly_codes, names_digest, read_classes

HERE = Path(__file__).resolve().parent


def fasta_index(path: Path) -> tuple[list[str], np.ndarray]:
    names, lengths, cur = [], [], 0
    with gzip.open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if names:
                    lengths.append(cur)
                names.append(line[1:].split()[0].decode())
                cur = 0
            else:
                cur += len(line.rstrip(b"\r\n"))
    lengths.append(cur)
    return names, np.array(lengths, dtype=np.int64)


def summary(cl, genome: np.ndarray) -> tuple[dict, dict]:
    w = cl.bases.sum(axis=1)
    sizes = np.diff(cl.start)
    genomes = np.empty(len(w))
    asms = np.empty(len(w))
    keys = {}
    for k in range(len(w)):
        s, e = cl.start[k], cl.start[k + 1]
        c = cl.c1[s:e]
        g = genome[c]
        genomes[k] = len(set(g[g >= 0].tolist()))
        asms[k] = len(set(cl.assembly[c].tolist()))
        keys[(cl.c1[s:e].tobytes(), cl.c2[s:e].tobytes())] = w[k]
    tot = w.sum()
    out = {"bases_M": round(tot / 1e6, 1), "classes": len(w),
           "placed_once": round(float(w[sizes == 1].sum() / tot), 4),
           "tie_size": round(float(np.average(sizes, weights=w)), 2),
           "genomes_per_tie": round(float(np.average(genomes, weights=w)), 3),
           "assemblies_per_tie": round(float(np.average(asms, weights=w)), 3)}  # fmt: skip
    return out, keys


def compare_columns(a: np.ndarray, b: np.ndarray, mask: np.ndarray) -> dict:
    la, lb = np.log1p(a[mask]), np.log1p(b[mask])
    return {"moved_0.1": round(float((np.abs(la - lb) > 0.1).mean()), 4),
            "pearson_log1p": round(float(np.corrcoef(la, lb)[0, 1]), 4)}  # fmt: skip


def read_table(path: Path) -> tuple[list[str], dict[str, np.ndarray]]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        names, rows = [], []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            names.append(f[0])
            rows.append(np.array(f[1:], dtype=np.float64))
    values = np.vstack(rows)
    return names, {h: values[:, j] for j, h in enumerate(header[1:])}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("site")
    p.add_argument("sam_dir", type=Path)
    p.add_argument("aemb_dir", type=Path)
    p.add_argument("--cap", type=int, default=100)
    p.add_argument("--samples", nargs="*", help="only these samples (default: all)")
    p.add_argument("--out", type=Path, help="output JSON (default: next to this script)")
    a = p.parse_args()
    ds = load_registry()[a.site]
    names, lengths = fasta_index(ds.path("contigs"))
    asm = assembly_codes(names, "C")
    index = {n: i for i, n in enumerate(names)}
    genome = np.full(len(names), -1, dtype=np.int64)
    gid: dict[str, int] = {}
    with open(ds.path("truth")) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            i = index.get(row["contig_id"])
            if i is not None:
                genome[i] = gid.setdefault(row["genome_id"], len(gid))
    card_names, card = read_table(ds.path("depth"))
    work_names, work = read_table(ds.path("depth_card_asm_em"))
    if card_names != names or work_names != names:
        raise SystemExit("the depth tables' contig order differs from the FASTA's")
    big = lengths >= 1000
    out: dict = {"site": a.site, "names_sha256": names_digest(names), "samples": {}}
    for s in a.samples or list(card):
        stats = json.loads((a.sam_dir / f"{s}.json").read_text())
        if stats["names_sha256"] != out["names_sha256"]:
            raise SystemExit(f"{s}: the SAM header's contigs differ from the FASTA's")
        sam = read_classes(a.sam_dir / f"{s}.classes.tsv.gz", names, lengths, "C")
        aemb = read_classes(a.aemb_dir / f"{s}.classes.tsv.gz", names, lengths, "C")
        sam_sum, sam_keys = summary(sam, genome)
        aemb_sum, aemb_keys = summary(aemb, genome)
        common = set(sam_keys) & set(aemb_keys)
        kept = {int(k): v for k, v in stats["kept_per_template"].items()}
        mapped = sum(v for k, v in kept.items() if k > 0)
        _, sam_depth = read_table(a.sam_dir / f"{s}.depth.tsv.gz")
        entry = {
            "sam": sam_sum | {
                "at_cap": round(sum(v for k, v in kept.items() if k >= a.cap) / mapped, 5),
                "templates": stats["templates"], "split_templates": stats["split_templates"],
                "em_iterations": stats["em"]["iterations"],
            },
            "aemb": aemb_sum,
            "sam_bases_in_shared_classes": round(sum(sam_keys[k] for k in common)
                                                 / sum(sam_keys.values()), 4),
            "aemb_bases_in_shared_classes": round(sum(aemb_keys[k] for k in common)
                                                  / sum(aemb_keys.values()), 4),
            "plain_vs_card": compare_columns(sam_depth[s], card[s], big),
            "asm_em_vs_e058": compare_columns(sam_depth[f"{s}_asm_em"], work[f"{s}_asm_em"], big),
        }  # fmt: skip
        out["samples"][s] = entry
        print(s, json.dumps(entry), flush=True)
    del asm
    (a.out or HERE / f"compare-classes-{a.site}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
