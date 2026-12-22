"""E073: combine saved embeddings into one ensemble features file (`binbench run --features`).

Usage: python mix73.py OUT.npz SRC[@A-B] [SRC[@A-B] ...]

Each SRC is a features file (`ids`, `x`, optionally `members`, the number of equal column
blocks in `x`); `@A-B` keeps its members A to B (0-based, inclusive). The kept members of all
sources sit side by side in OUT (`members` = their count), rows in the first source's order.
Every source must hold the same contigs.
"""

from __future__ import annotations

import json
import sys

import numpy as np


def main(out, specs):
    ids, blocks = None, []
    for spec in specs:
        path, _, keep = spec.partition("@")
        with np.load(path, allow_pickle=False) as npz:
            names = [str(c) for c in npz["ids"]]
            x = np.asarray(npz["x"], dtype=np.float32)
            members = int(npz["members"]) if "members" in npz.files else 1
        if x.shape[1] % members:
            sys.exit(f"{path}: {x.shape[1]} columns do not split into {members} members")
        width = x.shape[1] // members
        lo, hi = (int(v) for v in keep.split("-")) if keep else (0, members - 1)
        if not 0 <= lo <= hi < members:
            sys.exit(f"{spec}: members {lo}-{hi} outside 0-{members - 1}")
        if ids is None:
            ids = names
            order = np.arange(len(names))
        else:
            if sorted(names) != sorted(ids):
                sys.exit(f"{path}: holds other contigs than {specs[0]}")
            index = {c: i for i, c in enumerate(names)}
            order = np.array([index[c] for c in ids])
        for m in range(lo, hi + 1):
            blocks.append(x[order, m * width : (m + 1) * width])
    if len({b.shape[1] for b in blocks}) != 1:
        sys.exit("members differ in width")
    x = np.hstack(blocks)
    np.savez(out, ids=np.array(ids), x=x, members=len(blocks))
    print(json.dumps({"out": out, "contigs": len(ids), "members": len(blocks),
                      "columns": int(x.shape[1])}))  # fmt: skip


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
