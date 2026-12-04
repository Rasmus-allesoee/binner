"""E054: the species, genus and family of every CAMI II dev genome (truth; experiments only).

Inputs, in `<data root>/cami2-taxonomy/` ($BINNER_DATA, default `data/`), downloaded
2026-12-04 from CAMI's store with the owner's approval (MD5 equal to the store's
ETags; copies in the bucket under `binner/datasets/cami2-taxonomy/`):
- `<container>.metadata.tsv`: CAMI's genome_ID -> NCBI_ID (the taxid of the
  downloaded genome) and OTU, per site;
- `nodes.dmp` and `names.dmp` from `taxdump_cami2_toy.tar.gz`, the taxonomy the
  data set was made with (nodes.dmp is byte-identical to dl_binner's verified
  copy).

Output: `<data root>/cami2-taxonomy/genome-taxonomy.tsv` with one row per (site,
genome): taxid, and the taxid and name at species, genus and family rank ("" if
the lineage has no node at that rank), plus a summary on stdout. Every genome of
each dev site's truth must be in the site's metadata.

Usage: pixi run python experiments/E054-taxonomy-headroom/taxonomy.py
"""

from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

from binbench.datasets import data_root, load_registry
from binbench.truth import load_truth

TAX = data_root() / "cami2-taxonomy"
SITES = {
    "cami2-oral": "CAMI_Oral",
    "cami2-gastrointestinal": "CAMI_Gastrointestinal_tract",
    "cami2-skin": "CAMI_Skin",
}
RANKS = ("species", "genus", "family")


def read_nodes(path: Path) -> tuple[dict[int, int], dict[int, str]]:
    parent, rank = {}, {}
    with open(path) as fh:
        for line in fh:
            f = line.split("\t|\t")
            taxid = int(f[0])
            parent[taxid] = int(f[1])
            rank[taxid] = f[2]
    return parent, rank


def read_names(path: Path, wanted: set[int]) -> dict[int, str]:
    names = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\t|\n").split("\t|\t")
            taxid = int(f[0])
            if taxid in wanted and f[3] == "scientific name":
                names[taxid] = f[1]
    return names


def lineage_at(taxid: int, parent: dict[int, int], rank: dict[int, str]) -> dict[str, int]:
    out = {}
    while True:
        if rank[taxid] in RANKS and rank[taxid] not in out:
            out[rank[taxid]] = taxid
        if parent[taxid] == taxid:
            return out
        taxid = parent[taxid]


def main() -> None:
    parent, rank = read_nodes(TAX / "nodes.dmp")
    registry = load_registry()
    rows = []
    for site, container in SITES.items():
        meta = {}
        with open(TAX / f"{container}.metadata.tsv") as fh:
            for rec in csv.DictReader(fh, delimiter="\t"):
                meta[rec["genome_ID"]] = int(rec["NCBI_ID"])
        truth = load_truth(registry[site].path("truth"))
        genomes = sorted(truth.genome_size)
        missing = [g for g in genomes if g not in meta]
        if missing:
            raise SystemExit(f"{site}: {len(missing)} truth genomes not in metadata: {missing[:5]}")
        for g in genomes:
            taxid = meta[g]
            if taxid not in parent:
                raise SystemExit(f"{site}: {g} has taxid {taxid}, not in nodes.dmp")
            rows.append((site, g, taxid, lineage_at(taxid, parent, rank)))
    wanted = {t for *_, lin in rows for t in lin.values()}
    names = read_names(TAX / "names.dmp", wanted)
    out = TAX / "genome-taxonomy.tsv"
    with open(out, "w") as fh:
        fh.write("site\tgenome_id\ttaxid\t" + "\t".join(f"{r}_taxid\t{r}" for r in RANKS) + "\n")
        for site, g, taxid, lin in rows:
            cells = []
            for r in RANKS:
                t = lin.get(r)
                cells += ["" if t is None else str(t), names.get(t, "") if t else ""]
            fh.write(f"{site}\t{g}\t{taxid}\t" + "\t".join(cells) + "\n")
    for site in SITES:
        mine = [lin for s, _, _, lin in rows if s == site]
        line = [f"{site}: {len(mine)} genomes"]
        for r in RANKS:
            have = [lin[r] for lin in mine if r in lin]
            counts = Counter(have)
            shared = sum(c for c in counts.values() if c > 1)
            line.append(f"{r} {len(counts)} ({len(mine) - len(have)} without), {shared} share one")
        print("; ".join(line))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
