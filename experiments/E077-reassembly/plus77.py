"""E077 iteration 4: RPs+, a rebuilt version that keeps the original's uncovered short contigs.

For every probed bin with an RPs version: the original's contigs shorter than 1 kb are aligned to
the RPs contigs (minimap2 `-x asm10`); a short contig is covered if at least 50% of its length
lies in blocks of at least 95% identity. RPs+ is RPs plus the short contigs that are not covered.

Usage: python plus77.py SAMPLE_DIR [MINIMAP2]
Writes SAMPLE_DIR/versions/<bin>__RPs+.fna (contig ids unchanged) and SAMPLE_DIR/plus.json.
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from reasm77 import fasta, write_fasta  # noqa: E402

SHORT, COVER, IDENTITY = 1000, 0.5, 0.95


def covered(short: list[tuple[str, str]], target: Path, minimap2: str) -> set[str]:
    if not short:
        return set()
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fh:
        for c, s in short:
            fh.write(f">{c}\n{s}\n")
        query = fh.name
    res = subprocess.run([minimap2, "-x", "asm10", "-t", "2", str(target), query],
                         capture_output=True, text=True, check=True)  # fmt: skip
    Path(query).unlink()
    blocks: dict[str, list] = defaultdict(list)
    for line in res.stdout.splitlines():
        f = line.split("\t")
        if int(f[10]) and int(f[9]) / int(f[10]) >= IDENTITY:
            blocks[f[0]].append((int(f[2]), int(f[3])))
    length = {c: len(s) for c, s in short}
    out = set()
    for c, iv in blocks.items():
        total, end = 0, -1
        for a, b in sorted(iv):
            if b > end:
                total += b - max(a, end)
                end = b
        if total >= COVER * length[c]:
            out.add(c)
    return out


def main(sample_dir: str, minimap2: str = "minimap2") -> None:
    d = Path(sample_dir) / "versions"
    record = {}
    for rps in sorted(d.glob("*__RPs.fna")):
        stem = rps.stem[: -len("__RPs")]
        original = list(fasta(d / f"{stem}__O.fna"))
        short = [(c, s) for c, s in original if len(s) < SHORT]
        cov = covered(short, rps, minimap2)
        keep = [(c, s) for c, s in short if c not in cov]
        write_fasta(d / f"{stem}__RPs+.fna", list(fasta(rps)) + keep)
        record[stem] = {"short": len(short), "short_bp": sum(len(s) for _, s in short),
                        "kept": len(keep), "kept_bp": sum(len(s) for _, s in keep)}  # fmt: skip
    json.dump(record, open(Path(sample_dir) / "plus.json", "w"), indent=1)
    kept = sum(v["kept_bp"] for v in record.values())
    short = sum(v["short_bp"] for v in record.values())
    print(json.dumps({"bins": len(record), "short_bp": short, "kept_bp": kept}))


if __name__ == "__main__":
    main(*sys.argv[1:])
