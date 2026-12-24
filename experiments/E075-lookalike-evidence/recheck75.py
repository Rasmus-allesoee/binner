"""E075 recheck (after the verdict): label ceilings with true labels, and the chimeric share.

E075's label arm (T) used Metabuli's GTDB labels, not true labels. This script asks whether
true labels change the verdict, and what the "unknown" leftover contamination is made of.

  python recheck75.py taxa            # writes scratch/e075/oral-{true,hybrid}-taxa.tsv.gz
  python recheck75.py evid true       # evid75's Oral arms base, +T, +all with true labels
  python recheck75.py evid hybrid     # true label values where Metabuli gives a label, else
                                      # Metabuli's (unknown contigs keep Metabuli's labels)
  python recheck75.py chimeric        # unknown bp in near-miss bins by label status, and
                                      # the default's bins without chimeric contigs (oracle)

Inputs: Oral real's truth and Metabuli taxa, E054's genome taxonomy (data/cami2-taxonomy),
E066's per-contig label status (scratch/e067/oral-labels), the default's bins
(scratch/e075/oral-mech-before.bins.tsv). Bins go to scratch/e075 for `binbench eval`.

"true" leaks: a missing label marks exactly the contigs the truth calls unknown, which are half
the flagged set, so its flagged AUC and NC are not a ceiling. "hybrid" keeps Metabuli's pattern
of missing labels and is the fair ceiling; its AUC against known foreign contigs is the number
to read.
"""

import collections
import csv
import glob
import gzip
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCR = ROOT / "scratch/e075"
TRUTH = ROOT / "data/cami2-oral-megahit/truth.tsv"
METABULI = ROOT / "data/cami2-oral-megahit/taxonomy/metabuli-gtdb226-taxa.tsv.gz"
GENOME_TAX = ROOT / "data/cami2-taxonomy/genome-taxonomy.tsv"
LABELS = ROOT / "scratch/e067/oral-labels"
BEFORE = SCR / "oral-mech-before.bins.tsv"


def truth():
    gen, ln = {}, {}
    with open(TRUTH) as fh:
        next(fh)
        for line in fh:
            c, g, n = line.rstrip("\n").split("\t")
            gen[c], ln[c] = g, int(n)
    return gen, ln


def genome_taxa():
    tax = {}
    with open(GENOME_TAX) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["site"] == "cami2-oral":
                tax[r["genome_id"]] = (r["family"], r["genus"], r["species"])
    return tax


def taxa() -> None:
    gen, _ = truth()
    tax = genome_taxa()
    with gzip.open(SCR / "oral-true-taxa.tsv.gz", "wt") as fo:
        fo.write("contig\tfamily\tgenus\tspecies\n")
        for c, g in gen.items():
            if g:
                fo.write(f"{c}\t" + "\t".join(tax[g]) + "\n")
    with gzip.open(METABULI, "rt") as fh, gzip.open(SCR / "oral-hybrid-taxa.tsv.gz", "wt") as fo:
        fo.write(next(fh))
        for line in fh:
            c, f, g, s = line.rstrip("\n").split("\t")
            if gen.get(c):
                tf, tg, ts = tax[gen[c]]
                f, g, s = (tf if f else ""), (tg if g else ""), (ts if s else "")
            fo.write(f"{c}\t{f}\t{g}\t{s}\n")
    print("wrote", SCR / "oral-true-taxa.tsv.gz", SCR / "oral-hybrid-taxa.tsv.gz")


def evid(kind: str) -> None:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import evid75 as E

    out = SCR / kind
    out.mkdir(exist_ok=True)
    for f in SCR.iterdir():  # evid75 reads its inputs from SCR; outputs must not overwrite E075's
        link = out / f.name
        if f.is_file() and not f.name.endswith((".bins.tsv", ".log")) and not link.exists():
            link.symlink_to(f)
    E.TAXA["oral"] = SCR / f"oral-{kind}-taxa.tsv.gz"
    E.HERE, E.SCR = out, out
    every = E.arms
    E.arms = lambda: {k: v for k, v in every().items() if k in ("base", "+T", "+all")}
    E.main("oral", None, ("0.9",))


def chimeric() -> None:
    gen, ln = truth()
    status = {}
    for f in glob.glob(str(LABELS / "*.labels.tsv.gz")):
        with gzip.open(f, "rt") as fh:
            h = next(fh).rstrip("\n").split("\t")
            i = h.index("status")
            for line in fh:
                r = line.rstrip("\n").split("\t")
                status[r[0]] = r[i]
    size = collections.Counter()
    for c, g in gen.items():
        if g:
            size[(re.match(r"(S\d+)", c).group(1), g)] += ln[c]
    bins = collections.defaultdict(list)
    with open(BEFORE) as fh:
        next(fh)
        for line in fh:
            c, b = line.rstrip("\n").split("\t")
            bins[b].append(c)
    near, every, n_near = collections.Counter(), collections.Counter(), 0
    for cs in bins.values():
        bp = sum(ln[c] for c in cs)
        per = collections.Counter()
        for c in cs:
            per[gen[c]] += ln[c]
        unknown = per.pop("", 0)
        if not per:
            continue
        g, gbp = per.most_common(1)[0]
        kinds = collections.Counter({"other genome": bp - gbp - unknown})
        for c in cs:
            if not gen[c]:
                kinds[status.get(c, "missing")] += ln[c]
        every.update(kinds)
        s = re.match(r"(S\d+)", cs[0]).group(1)
        if gbp / size[(s, g)] > 0.9 and 0.85 <= gbp / bp < 0.95:
            n_near += 1
            near.update(kinds)
    near_name = f"near-miss bins ({n_near}: > 90% complete, purity 0.85-0.95)"
    for name, k in ((near_name, near), ("all bins", every)):
        t = sum(k.values())
        print(name, {a: f"{b / 1e6:.2f} Mbp ({b / t:.0%})" for a, b in k.most_common()})
    path = SCR / "oral-oracle-nochimeric.bins.tsv"
    with open(BEFORE) as fh, open(path, "w") as fo:
        fo.write(next(fh))
        for line in fh:
            if status.get(line.split("\t", 1)[0]) != "chimeric":
                fo.write(line)
    print("wrote", path)


if __name__ == "__main__":
    {"taxa": taxa, "chimeric": chimeric}.get(sys.argv[1], lambda: evid(sys.argv[2]))()
