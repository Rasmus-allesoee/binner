"""E064: every CAMI II marine genome's taxonomy, novelty and abundance (truth; experiments only).

Input: the marine dataset's `setup/` folder (CAMI's `metadata.tsv` and the ten
`taxonomic_profile_<n>.txt`, MD5-checked in job A; `binbench prepare --site marine`).
The profiles' strain rows give each genome's lineage (TAXPATH: superkingdom, phylum,
class, order, family, genus, species, strain) and its abundance per sample.

Outputs:
- `marine-genomes.tsv` next to this script: genome_id, taxid (CAMI's NCBI_ID), the
  profiles' strain id, species,
  genus and family taxids and names, CAMI's novelty category, OTU, the ten samples'
  abundances (percent), the number of samples with abundance > 0, and the number of
  genomes of its species;
- with `--taxonomy PATH`: the marine rows (site cami2-marine) written into E054's
  genome-taxonomy table at PATH (any old marine rows replaced), which E054's, E061's and
  E062's tools read for the species and genus of each genome.

Usage: pixi run python experiments/E064-marine-dev-site/genomes.py SETUP_DIR
       [--taxonomy data/cami2-taxonomy/genome-taxonomy.tsv]
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
SITE = "cami2-marine"
SAMPLES = [f"S{n}" for n in range(10)]
RANK_INDEX = {"family": 4, "genus": 5, "species": 6}
TAXONOMY_FIELDS = ("site", "genome_id", "taxid", "species_taxid", "species", "genus_taxid",
                   "genus", "family_taxid", "family")  # fmt: skip


def read_profiles(setup: Path) -> dict[str, dict]:
    genomes: dict[str, dict] = {}
    for n, sample in enumerate(SAMPLES):
        with open(setup / f"taxonomic_profile_{n}.txt") as fh:
            for line in fh:
                if line.startswith("@") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if f[1] != "strain" or len(f) < 6 or not f[5]:
                    continue
                path, names = f[2].split("|"), f[3].split("|")
                row = genomes.setdefault(f[5], {"taxid": f[0], "path": path, "names": names,
                                                "otu": f[6] if len(f) > 6 else ""})  # fmt: skip
                if row["path"] != path:
                    raise ValueError(f"{f[5]}: lineage differs between samples")
                row[sample] = float(f[4])
    return genomes


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("setup", type=Path)
    p.add_argument("--taxonomy", type=Path, help="E054's genome-taxonomy table to update")
    a = p.parse_args()
    with open(a.setup / "metadata.tsv") as fh:
        meta = {r["genome_ID"]: r for r in csv.DictReader(fh, delimiter="\t")}
    genomes = read_profiles(a.setup)
    if set(genomes) != set(meta):
        raise SystemExit(f"profiles and metadata differ: {len(genomes)} against {len(meta)}")
    rows = []
    for gid in sorted(genomes):
        g = genomes[gid]
        row = {"genome_id": gid, "taxid": meta[gid]["NCBI_ID"], "strain_id": g["taxid"]}
        for rank, i in RANK_INDEX.items():
            row[f"{rank}_taxid"] = g["path"][i] if i < len(g["path"]) else ""
            row[rank] = g["names"][i] if i < len(g["names"]) else ""
        row["novelty"] = meta[gid]["novelty_category"]
        row["otu"] = meta[gid]["OTU"]
        for s in SAMPLES:
            row[s] = g.get(s, 0.0)
        row["samples_present"] = sum(1 for s in SAMPLES if g.get(s, 0.0) > 0)
        rows.append(row)
    per_species = Counter(r["species_taxid"] for r in rows if r["species_taxid"])
    for r in rows:
        r["species_genomes"] = per_species[r["species_taxid"]] if r["species_taxid"] else 1
    fields = ["genome_id", "taxid", "strain_id", "species_taxid", "species", "genus_taxid", "genus",
              "family_taxid", "family", "novelty", "otu", *SAMPLES, "samples_present",
              "species_genomes"]  # fmt: skip
    out = HERE / "marine-genomes.tsv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{out}: {len(rows)} genomes; novelty {dict(Counter(r['novelty'] for r in rows))}")
    print(f"species with several genomes: {sum(1 for v in per_species.values() if v > 1)} "
          f"({sum(v for v in per_species.values() if v > 1)} genomes)")  # fmt: skip
    if a.taxonomy:
        kept = []
        if a.taxonomy.exists():
            with open(a.taxonomy) as fh:
                kept = [r for r in csv.DictReader(fh, delimiter="\t") if r["site"] != SITE]
        a.taxonomy.parent.mkdir(parents=True, exist_ok=True)
        with open(a.taxonomy, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=TAXONOMY_FIELDS, delimiter="\t",
                               lineterminator="\n", extrasaction="ignore")  # fmt: skip
            w.writeheader()
            w.writerows(kept)
            w.writerows({"site": SITE, **r} for r in rows)
        print(f"{a.taxonomy}: {len(kept)} rows of other sites kept, {len(rows)} marine rows")


if __name__ == "__main__":
    main()
