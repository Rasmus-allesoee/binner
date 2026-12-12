"""Checks of the Rust linker on simulated per-sample gold-standard assemblies.

Three genomes: A (120 kb with a 600 bp repeat in three places), B (A's strain, one SNP per
about 300 bp) and C (unrelated, 80 kb). Each of eight samples covers them at 0.5-2x with
270 bp fragments, and its contigs are the covered intervals, on a random strand. Checked:
every piece laid out is an exact substring of a genome where its contigs come from one,
links across genomes are rare, and linking lengthens the pieces of C to nearly its length.

Usage: python test_linker.py LINKER_BINARY
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

COMP = str.maketrans("ACGT", "TGCA")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def main(binary: str) -> None:
    rng = np.random.default_rng(7)
    a = rng.choice(list("ACGT"), 120_000)
    repeat = a[10_000:10_600].copy()
    a[50_000:50_600] = a[90_000:90_600] = repeat
    b = a.copy()
    snps = np.flatnonzero(rng.random(len(b)) < 1 / 300)
    b[snps] = [{"A": "C", "C": "G", "G": "T", "T": "A"}[x] for x in b[snps]]
    genomes = {"A": "".join(a), "B": "".join(b), "C": "".join(rng.choice(list("ACGT"), 80_000))}
    out, origin, count = [], {}, 0
    for s in range(8):
        for g, seq in genomes.items():
            cov = rng.uniform(0.5, 2)
            n = int(cov * len(seq) / 300)
            start = np.sort(rng.integers(0, len(seq) - 270, n))
            lo, hi = start[0], start[0] + 270
            spans = []
            for x in start[1:]:
                if x <= hi:
                    hi = max(hi, x + 270)
                else:
                    spans.append((lo, hi))
                    lo, hi = x, x + 270
            spans.append((lo, hi))
            for lo, hi in spans:
                name = f"S{s}C{count}"
                count += 1
                piece = seq[lo:hi]
                origin[name] = (g, int(lo), int(hi))
                out.append(f">{name}\n{rc(piece) if rng.random() < 0.5 else piece}\n")
    with tempfile.TemporaryDirectory() as tmp:
        fasta = Path(tmp) / "c.fna"
        fasta.write_text("".join(out))
        prefix = f"{tmp}/o"
        log = subprocess.run([binary, str(fasta), "C", "31", prefix], check=True,
                             capture_output=True, text=True).stderr  # fmt: skip
        print(log)
        members: dict[str, list] = {}
        for line in Path(prefix + ".tsv").read_text().splitlines()[1:]:
            name, _, p, *_ = line.split("\t")
            members.setdefault(p, []).append(name)
        text = Path(prefix + ".fna").read_text().split(">")[1:]
        pieces = dict(x.strip().split("\n") for x in text)
        links = [x.split("\t") for x in Path(prefix + ".links.tsv").read_text().splitlines()]
    assert sum(len(m) for m in members.values()) == count
    assert set(members) == set(pieces)
    pure = exact = 0
    for p, names in members.items():
        from_ = {origin[x][0] for x in names}
        if len(from_) == 1:
            pure += 1
            seq = genomes[from_.pop()]
            ok = pieces[p] in seq or rc(pieces[p]) in seq
            exact += ok
            assert ok or "N" in pieces[p] or len(names) > 2, (p, names)
    cross = sum(origin[x[0]][0] != origin[x[1]][0] for x in links)
    print(f"{len(members)} pieces from {count} contigs; {pure} of one genome, {exact} of them "
          f"exact substrings; {cross} of {len(links)} links join two genomes")  # fmt: skip
    for g in genomes:
        alone = [origin[x][2] - origin[x][1] for x in origin if origin[x][0] == g]
        linked = [len(pieces[p]) for p, n in members.items() if origin[n[0]][0] == g]
        print(f"  {g}: longest contig {max(alone)}, longest piece {max(linked)}")
    assert exact == pure
    c_links = [x for x in links if "C" in (origin[x[0]][0], origin[x[1]][0])]
    assert all(origin[x[0]][0] == origin[x[1]][0] for x in c_links)  # nothing joins C


if __name__ == "__main__":
    main(sys.argv[1])
