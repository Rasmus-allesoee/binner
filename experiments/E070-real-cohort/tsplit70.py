"""E070: the product's taxonomy split on a logged binning, exactly as `binner run` applies it.

Usage: python tsplit70.py CONTIGS BINS TAXA CONFIG OUT

CONTIGS is the dataset's FASTA, BINS a logged bins.tsv (the default's run), TAXA a taxa file
(`binner taxa --metabuli`), CONFIG a v0 config with `taxonomy_split` (configs/taxonomy.yaml).
Writes OUT (contig_id, bin_id) and OUT.json: the split's counts, as the pipeline records them.
The code path is `binner.pipeline`'s last step (`binner.taxonomy.split_bins`); E069 found the
product's split of a run identical to this offline split of the same run's bins.
"""

from __future__ import annotations

import json
import sys

import numpy as np

from binner.io import read_bins, read_fasta
from binner.pipeline import Config
from binner.taxonomy import read_taxa, split_bins

SEPARATOR = "C"  # the card's split_separator


def main(contigs: str, bins: str, taxa: str, config_path: str, out: str) -> None:
    config = Config.from_yaml(config_path)
    if config.taxonomy_split == "off":
        raise SystemExit(f"{config_path} sets no taxonomy_split")
    binning = read_bins(bins)
    length_of = {name: len(seq) for name, seq in read_fasta(contigs) if name in binning}
    names = list(binning)
    by_sample = config.multisplit != "off"
    split, stats = split_bins(
        names,
        [binning[c] for c in names],
        read_taxa(taxa, names, config.taxonomy_split),
        np.array([length_of[c] for c in names], dtype=np.int64),
        [c.split(SEPARATOR, 1)[0] for c in names] if by_sample else None,
        config.min_bin_bp,
        tag=config.taxonomy_split[0],
    )
    with open(out, "w") as fh:
        fh.write("contig_id\tbin_id\n")
        for contig in names:  # contigs of small foreign groups leave their bin: not written
            if contig in split:
                fh.write(f"{contig}\t{split[contig]}\n")
    stats |= {"config": config_path, "digest": config.digest(), "bins_in": len(set(binning.values())),
              "bins_out": len(set(split.values()))}  # fmt: skip
    with open(out + ".json", "w") as fh:
        json.dump(stats, fh, indent=1)
    print(json.dumps(stats))


if __name__ == "__main__":
    main(*sys.argv[1:6])
