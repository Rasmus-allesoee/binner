"""E067: genome copies reachable under the product's calibrated tolerant linker (truth to score).

Runs `binner.link.tolerance` + `binner.link.link` (E066's default linker, D046) for each scale A
and scores the pieces with E066's `sweep.score` (raw and clean reachability, E065's definition),
beside no linking. Compare with E066's oracle (every same-genome overlap: 499 copies, 143
genomes on Oral's real assembly).

Usage: python reach67.py CONTIGS LABELS_DIR OUT_JSON [--scales 8,12,16] [--threads 6]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E066-real-assemblies"))
import diagnose as D  # noqa: E402
import sweep as S  # noqa: E402

from binner import link  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("contigs")
    ap.add_argument("labels")
    ap.add_argument("out")
    ap.add_argument("--scales", default="8,12,16")
    ap.add_argument("--threads", type=int, default=6)
    a = ap.parse_args()
    contigs = link.read_contigs(a.contigs, "C")
    sample, length = contigs.sample, contigs.length
    genome, _, _ = D.read_labels(Path(a.labels), contigs.names)
    out = {"none": D.reachable(length.astype(np.int64), genome, sample, length), "arms": {}}
    print(json.dumps(out), flush=True)
    for scale in (float(x) for x in a.scales.split(",")):
        t0 = time.time()
        eps, cal = link.tolerance(contigs, scale, threads=a.threads)
        pieces = link.link(contigs, threads=a.threads, eps=eps)
        row = {"eps": eps, "seconds": round(time.time() - t0, 1), "stats": pieces.stats}
        row.update(S.score(pieces, genome, sample, length))
        out["arms"][str(scale)] = row
        print(json.dumps({"scale": scale, "eps": round(eps, 4), "seconds": row["seconds"],
                          "purity": row["purity"], "raw": row["raw"], "clean": row["clean"]}),
              flush=True)  # fmt: skip
        Path(a.out).write_text(json.dumps(out, indent=1, default=float) + "\n")


if __name__ == "__main__":
    main()
