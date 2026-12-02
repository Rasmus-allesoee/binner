"""Check that `binner.select.dastool` reproduces E045's DAS Tool selection exactly.

E045's `marker_select.py` ran DAS Tool on its primary pool (E032 post, SemiBin2
and SemiBin2 pre-reclustering bins on `dlbinner-oral-pooled`). Its output
without the split-gene merge rule was byte-identical to the output with it
(E045 note). Here both implementations run on the same pool and marker copies
(merge rule off), and the selected bins must agree name by name, contig by
contig, with the same scores.

Inputs: the same as E045 (dl_binner's E024 features and Oral marker evidence,
checked by SHA-256). Output: a summary on stdout; exit code 1 on any difference.

Usage: pixi run python experiments/E049-v0-pipeline/check_port.py
"""

from __future__ import annotations

import hashlib
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import sparse

from binner.io import read_bins
from binner.select import dastool

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E045-marker-selection"))
import marker_select as e045  # noqa: E402


def main() -> int:
    for path, expected in e045.SHA.items():
        if e045.sha256(path) != expected:
            raise SystemExit(f"checksum mismatch: {path}")
    features = np.load(e045.FEATURES)
    ids = [str(x) for x in features["ids"]]
    lengths = features["lengths"].astype(np.int64)
    index = {c: i for i, c in enumerate(ids)}
    markers = e045.load_markers(index, merge_split=False)

    bins: dict[str, set[int]] = {}
    for output in e045.POOLS["primary"]:
        members: dict[str, set[int]] = defaultdict(set)
        for contig, label in read_bins(e045.BINS / e045.OUTPUTS[output]).items():
            members[f"{output}:{label}"].add(index[contig])
        bins.update(members)

    start = time.perf_counter()
    old, _, _ = e045.dastool(bins, markers, lengths)
    t_old = time.perf_counter() - start

    families = sorted({c.family for copies in markers.copies.values() for c in copies})
    fam = {f: i for i, f in enumerate(families)}
    rows, cols = [], []
    for contig, copies in markers.copies.items():
        for c in copies:
            rows.append(contig)
            cols.append(fam[c.family])
    counts = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.int32), (rows, cols)),
        shape=(len(ids), markers.panel),
    )
    pool = [(name, np.array(sorted(c))) for name, c in bins.items()]
    start = time.perf_counter()
    new, stats = dastool(pool, counts, lengths)
    t_new = time.perf_counter() - start

    def digest(selection) -> str:
        h = hashlib.sha256()
        for name, contigs in selection:
            h.update(f"{name}:{','.join(map(str, sorted(contigs)))};".encode())
        return h.hexdigest()

    a = [(n, sorted(c)) for n, c, _ in old]
    b = [(s.name, s.contigs.tolist()) for s in new]
    scores_old = np.array([q["score"] for _, _, q in old])
    scores_new = np.array([s.score for s in new])
    same = a == b and np.allclose(scores_old, scores_new, rtol=0, atol=1e-12)
    print(f"E045 implementation: {len(a)} bins in {t_old:.1f} s, digest {digest(a)[:16]}")
    print(f"binner.select:       {len(b)} bins in {t_new:.1f} s, digest {digest(b)[:16]}")
    print(f"pool statistics: {stats}")
    print("identical selections" if same else "SELECTIONS DIFFER")
    return 0 if same else 1


if __name__ == "__main__":
    raise SystemExit(main())
