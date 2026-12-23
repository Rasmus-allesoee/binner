"""E074: write cleaned pieces as a binning TSV (contig_id, bin_id) for `binbench eval`.

Usage: python export74.py SITE NPY OUT_TSV
The run's own pieces, with those in NPY (reach74.py or clean74.py output) replacing theirs.
"""

from __future__ import annotations

import sys

import numpy as np

import lib74 as L

run = L.load(sys.argv[1])
pieces = dict(run.pieces)
pieces.update({tuple(k): v for k, v in np.load(sys.argv[2], allow_pickle=True)})
with open(sys.argv[3], "w") as fo:
    fo.write("contig_id\tbin_id\n")
    for c, b in L.binning(run, pieces).items():
        fo.write(f"{c}\t{b}\n")
