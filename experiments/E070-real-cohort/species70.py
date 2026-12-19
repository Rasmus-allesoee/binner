"""E070: distinct species among the NC bins of several binnings, by skani (no truth).

Usage: python species70.py CONTIGS SKANI THREADS OUT_JSON LABEL=BINS=METRICS [...]

Each binning's bins (split by sample, separator "C", as CheckM2 scored them) and its CheckM2
metrics.json (`binbench eval`/`run`). The NC bins of all binnings together are deduplicated by
content (the CheckM2 cache key), compared all against all with `skani triangle`, and clustered
greedily: by quality (completeness - 5 x contamination), then size, each bin joins the first
cluster whose centre it matches at ANI >= 95% with an aligned fraction >= 15% both ways (galah's
defaults), or starts a cluster. Per binning: the clusters (species) it reaches, its
species-sample pairs, and, against the first binning, the species and pairs only one of the two
has.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

from binbench.metrics import split_by_sample
from binner.io import read_bins, read_fasta

SEP = "C"
ANI, AF = 95.0, 15.0


def greedy(order: list[str], edges: dict[str, set[str]]) -> dict[str, str]:
    """{bin key: centre key}: each key joins the first centre it matches, or becomes one."""
    centres: list[str] = []
    centre_of: dict[str, str] = {}
    for key in order:
        hit = next((c for c in centres if c in edges.get(key, ())), None)
        if hit is None:
            centres.append(key)
            hit = key
        centre_of[key] = hit
    return centre_of


def read_edges(path: Path) -> dict[str, set[str]]:
    """Pairs at ANI >= 95 and aligned fraction >= 15% both ways, from skani's edge list."""
    edges: dict[str, set[str]] = defaultdict(set)
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            a, b = Path(f[col["Ref_file"]]).stem, Path(f[col["Query_file"]]).stem
            ok = (float(f[col["ANI"]]) >= ANI and float(f[col["Align_fraction_ref"]]) >= AF
                  and float(f[col["Align_fraction_query"]]) >= AF)  # fmt: skip
            if ok and a != b:
                edges[a].add(b)
                edges[b].add(a)
    return edges


def main(contigs: str, skani: str, threads: str, out: str, *arms: str) -> None:
    nc: dict[str, dict] = {}  # key -> bin
    by_arm: dict[str, list[tuple[str, str]]] = {}  # label -> [(key, sample)]
    for arm in arms:
        label, bins, metrics = arm.split("=")
        binning = split_by_sample(read_bins(bins), SEP)
        members: dict[str, list[str]] = defaultdict(list)
        for contig, b in binning.items():
            members[b].append(contig)
        rows = [r for r in json.load(open(metrics))["rows"] if r["nc"]]
        by_arm[label] = [(r["key"], r["sample"]) for r in rows]
        for r in rows:
            nc.setdefault(r["key"], {"contigs": members[r["bin"]], "bp": r["bp"],
                                     "quality": r["completeness"] - 5 * r["contamination"]})  # fmt: skip
    wanted: dict[str, list[str]] = defaultdict(list)  # a contig may sit in several arms' bins
    for k, b in nc.items():
        for c in b["contigs"]:
            wanted[c].append(k)
    work = Path(tempfile.mkdtemp(prefix="species70-"))
    try:
        for name, seq in read_fasta(contigs):
            for key in wanted.get(name, ()):  # append: one file per bin, none held open
                with open(work / f"{key}.fna", "a") as fh:
                    fh.write(f">{name}\n{seq}\n")
        files = sorted(work.glob("*.fna"))
        (work / "list.txt").write_text("".join(f"{p}\n" for p in files))
        subprocess.run([skani, "triangle", "-l", str(work / "list.txt"), "-t", threads, "-E",
                        "-o", str(work / "edges.tsv")], check=True)  # fmt: skip
        edges = read_edges(work / "edges.tsv")
    finally:
        shutil.rmtree(work, ignore_errors=True)
    order = sorted(nc, key=lambda k: (-nc[k]["quality"], -nc[k]["bp"], k))
    centre = greedy(order, edges)
    report = {"nc_bins_unique": len(nc), "species": len(set(centre.values())),
              "rule": f"ANI >= {ANI}, aligned fraction >= {AF}% both ways, greedy by quality",
              "arms": {}}  # fmt: skip
    first = None
    for label, pairs in by_arm.items():
        species = {centre[k] for k, _ in pairs}
        sp_pairs = {(centre[k], s) for k, s in pairs}
        entry = {"nc_bins": len(pairs), "species": len(species), "species_sample_pairs": len(sp_pairs)}
        if first is None:
            first = (label, species, sp_pairs)
        else:
            entry |= {f"species_only_here_vs_{first[0]}": len(species - first[1]),
                      f"species_only_in_{first[0]}": len(first[1] - species),
                      f"pairs_only_here_vs_{first[0]}": len(sp_pairs - first[2]),
                      f"pairs_only_in_{first[0]}": len(first[2] - sp_pairs)}  # fmt: skip
        report["arms"][label] = entry
    with open(out, "w") as fh:
        json.dump(report, fh, indent=1)
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
