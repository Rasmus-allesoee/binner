"""E066 step 1b: what a tolerant linker reaches on real contigs, and how clean its pieces are.

Truth (label.py's labels) is used only to score. For each tolerance `eps`, the pieces of
`tolerant.link(contigs, eps, hang=HANG)` (`eps = 0`: `binner.link`, D045's exact linker) are
scored by
- the linker's own counts (overlaps, ambiguous ends, links) and its time;
- reachable copies and genomes (diagnose.py's E065 definition) with every piece's span: `raw`;
- the same with a contig's piece span counted only if the piece is clean, at least `PURE` of
  its labelled bp from one genome: `clean`. A giant chimera makes everything "reachable"; it
  makes nothing clean;
- the purity of pieces of several contigs: their majority genome's share of their labelled
  bp, and the share of that bp in pieces below `PURE`.

Usage: python sweep.py NAME CONTIGS LABELS_DIR [--eps 0,0.005,...] [--hang 10] [--threads N]
       [--no-sample-rules]
Output: sweep-NAME.json beside this script, and one line per tolerance on stdout.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
sys.path.insert(0, str(HERE))

import diagnose as D  # noqa: E402
import tolerant as T  # noqa: E402

from binner import link as L  # noqa: E402

PURE = 0.95


def score(pieces, genome: np.ndarray, sample: np.ndarray, length: np.ndarray) -> dict:
    """Purity of multi-contig pieces and raw and clean reachability (module docstring)."""
    piece = pieces.piece
    n_piece = int(piece.max()) + 1
    members = np.bincount(piece, minlength=n_piece)
    lab = genome >= 0
    g1 = int(genome.max()) + 1
    key = piece[lab].astype(np.int64) * g1 + genome[lab]
    uniq, inv = np.unique(key, return_inverse=True)
    bp = np.bincount(inv, length[lab].astype(np.float64))
    owner = uniq // g1
    total = np.bincount(owner, bp, minlength=n_piece)
    major = np.zeros(n_piece)
    np.maximum.at(major, owner, bp)
    genomes_in = np.bincount(owner, minlength=n_piece)
    purity = np.divide(major, total, out=np.ones(n_piece), where=total > 0)
    multi = members > 1
    clean = (~multi) | (purity >= PURE)
    span = pieces.span[piece]
    clean_span = np.where(clean[piece], span, length).astype(np.int64)
    linked_bp = float(total[multi].sum())
    return {
        "pieces_of_several_contigs": int(multi.sum()),
        "labelled_bp_in_them": int(linked_bp),
        "purity": round(float(major[multi].sum() / max(linked_bp, 1)), 4),
        "bp_share_in_impure": round(float(total[multi & ~clean].sum() / max(linked_bp, 1)), 4),
        "largest_piece_genomes": int(genomes_in.max()),
        "longest_piece_bp": int(pieces.span.max()),
        "raw": D.reachable(span, genome, sample, length),
        "clean": D.reachable(clean_span, genome, sample, length),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("contigs")
    ap.add_argument("labels")
    ap.add_argument("--eps", default="0,0.005,0.01,0.02,0.03,0.05")
    ap.add_argument("--hang", type=int, default=T.HANG)
    ap.add_argument("--threads", type=int, default=None)
    ap.add_argument(
        "--no-sample-rules",
        action="store_true",
        help="own-sample and same-sample contigs over an end only vote (tolerant.py)",
    )
    args = ap.parse_args()
    contigs = L.read_contigs(args.contigs, "C")
    sample, length = contigs.sample, contigs.length
    genome, _, _ = D.read_labels(Path(args.labels), contigs.names)
    none = D.reachable(length.astype(np.int64), genome, sample, length)
    out: dict = {
        "name": args.name,
        "contigs": len(length),
        "hang": args.hang,
        "sample_rules": not args.no_sample_rules,
        "none": none,
        "arms": {},
    }
    print(json.dumps({"none": none}), flush=True)
    for eps in (float(x) for x in args.eps.split(",")):
        t0 = time.time()
        if eps == 0:
            pieces = L.link(contigs, threads=args.threads)
        else:
            pieces = T.link(
                contigs,
                eps,
                threads=args.threads,
                hang=args.hang,
                sample_rules=not args.no_sample_rules,
            )
        row = {"seconds": round(time.time() - t0, 1), "linker": pieces.stats}
        row.update(score(pieces, genome, sample, length))
        out["arms"][str(eps)] = row
        brief = {k: row[k] for k in ("seconds", "purity", "bp_share_in_impure", "raw", "clean")}
        brief["links"] = pieces.stats["links"]
        brief["ambiguous_ends"] = pieces.stats["ambiguous_ends"]
        print(json.dumps({"eps": eps, **brief}), flush=True)
        (HERE / f"sweep-{args.name}.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
