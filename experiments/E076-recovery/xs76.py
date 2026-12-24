"""E076: cross-sample homology evidence for recruitment (R-xs), label-free.

The cohort's own NC bins are references that no database holds. Each sample's CheckM2-NC
bins (the default's run) form a reference set; contigs of the other samples are aligned to it
with minimap2 (asm20, base-level alignment):
- unbinned contigs of at least 1 kb (the recruiter's universe), whole;
- each bin's contigs of at least 3 kb, up to 400 kb per bin (to measure bin-to-bin identity).
A bin p's *references* are the other samples' NC bins onto which at least 30% of p's
aligned-sample bp maps at >= 95% identity (species-level ANI; no labels). For an unbinned
contig i and a bin p of its sample, the features are: xs_ident, the best block identity of i
to p's references (0 if none), xs_cov, the share of i covered by those blocks, xs_refs, how
many of p's references i hits, and xs_other, i's best identity to any reference that is not
one of p's.

References are the bins our own 107-marker estimate rates NC (selection.tsv: > 90%, < 5%), as
the product would choose them; `cm2` uses CheckM2's NC calls instead (the first cohort run).

Usage: python xs76.py SITE [ours|cm2]   (minimap2 from the assembly environment, 6 threads)
Writes scratch/e076/xs-SITE-REFS/*.paf and scratch/e076/xs76-SITE[-cm2].npz
(pairs for every unbinned contig with a hit and every bin of its sample that has references).
"""

from __future__ import annotations

import csv
import gzip
import json
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "E074-gene-content-quality"))
import lib74 as L  # noqa: E402

MM2 = L.ROOT / ".pixi/envs/assembly/bin/minimap2"
OUT = L.ROOT / "scratch" / "e076" / "xs"
MIN_PIECE_BP = 100_000
PIECE_SAMPLE_BP = 400_000
REF_ANI = 0.95
REF_SHARE = 0.30


def main(site: str, refs_by: str) -> None:
    out_dir = OUT.parent / f"xs-{site}-{refs_by}"
    out_dir.mkdir(parents=True, exist_ok=True)
    run = L.load(site)
    keys = [k for k, v in run.pieces.items() if run.lengths[v].sum() >= MIN_PIECE_BP]
    if refs_by == "cm2":
        rows = json.load(open(L.SCRATCH / site / "metrics.json"))["rows"]
        nc = {tuple(r["bin"].split("|")) for r in rows if r["nc"]}
    else:
        ours = set()
        with open(L.SCRATCH / site / "selection.tsv") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if float(row["completeness"]) > 90 and float(row["contamination"]) < 5:
                    ours.add(row["bin_id"])
        nc = {k for k in keys if k[0] in ours}
    print(f"{site}: {len(nc)} reference bins ({refs_by})", flush=True)
    pkey = {k: f"{k[0]}|{k[1]}" for k in keys}
    owner = {}
    for k in keys:
        for i in run.pieces[k]:
            owner[str(run.ids[i])] = pkey[k]
    binned = set()
    for v in run.pieces.values():
        binned.update(str(run.ids[i]) for i in v)
    ref_of = {}  # contig -> reference piece (NC pieces)
    for k in keys:
        if k in nc:
            for i in run.pieces[k]:
                ref_of[str(run.ids[i])] = pkey[k]
    # the query sample of each piece: contigs >= 3 kb, longest first, up to PIECE_SAMPLE_BP
    qpiece = set()
    for k in keys:
        idx = run.pieces[k]
        idx = idx[np.argsort(-run.lengths[idx])]
        tot = 0
        for i in idx:
            if run.lengths[i] < 3000 or tot >= PIECE_SAMPLE_BP:
                break
            qpiece.add(str(run.ids[i]))
            tot += run.lengths[i]
    unb = {str(c) for c in run.ids} - binned
    samples = run.sample_names
    if not all((out_dir / f"ref-{s}.fa").exists() for s in samples):
        t0 = time.time()
        refs = {s: open(out_dir / f"ref-{s}.fa", "w") for s in samples}
        qs = {s: open(out_dir / f"q-{s}.fa", "w") for s in samples}
        name, seq = None, []

        def flush():
            if name is None:
                return
            s = L.sample_of(name)
            if name in ref_of:
                refs[s].write(f">{name}\n{''.join(seq)}\n")
            if name in unb or name in qpiece:
                qs[s].write(f">{name}\n{''.join(seq)}\n")

        with gzip.open(L.SITES[site]["contigs"], "rt") as fh:
            for line in fh:
                if line[0] == ">":
                    flush()
                    name, seq = line[1:].split()[0], []
                else:
                    seq.append(line.strip())
        flush()
        for f in list(refs.values()) + list(qs.values()):
            f.close()
        print(f"fasta written in {time.time() - t0:.0f} s", flush=True)
    for s in samples:
        paf = out_dir / f"hits-{s}.paf"
        if paf.exists():
            continue
        t0 = time.time()
        others = [str(out_dir / f"q-{o}.fa") for o in samples if o != s]
        cmd = f"set -o pipefail; cat {' '.join(others)} | {MM2} -x asm20 -c --secondary=no -t 6 {out_dir / f'ref-{s}.fa'} - "
        cmd += f"| awk -F'\\t' '$11 >= 500 && $10 / $11 >= 0.9' > {paf}.tmp && mv {paf}.tmp {paf}"
        subprocess.run(cmd, shell=True, check=True, stderr=subprocess.DEVNULL, executable="/bin/bash")
        print(f"{s}: aligned in {time.time() - t0:.0f} s", flush=True)
    # parse hits: per (query contig, reference piece) best identity and covered bp
    best = defaultdict(float)
    cov = defaultdict(int)
    for s in samples:
        with open(out_dir / f"hits-{s}.paf") as fh:
            for line in fh:
                f = line.split("\t")
                q, tname = f[0], f[5]
                ident = int(f[9]) / int(f[10])
                r = ref_of.get(tname)
                if r is None:
                    continue
                key = (q, r)
                best[key] = max(best[key], ident)
                cov[key] += int(f[3]) - int(f[2])
    qlen = {str(c): int(n) for c, n in zip(run.ids, run.lengths, strict=True)}
    # bin-to-bin references from the pieces' sampled contigs
    piece_q = defaultdict(int)
    for c in qpiece:
        if c in owner:
            piece_q[owner[c]] += qlen[c]
    p2r = defaultdict(int)
    for (q, r), b in best.items():
        if q in qpiece and q in owner and b >= REF_ANI:
            p2r[(owner[q], r)] += min(cov[(q, r)], qlen[q])
    refs_of = defaultdict(set)
    for (p, r), v in p2r.items():
        if v >= REF_SHARE * piece_q[p]:
            refs_of[p].add(r)
    print(f"{len(refs_of)} of {len(keys)} bins have references; "
          f"{sum(1 for k in keys if pkey[k] in refs_of and k not in nc)} non-NC", flush=True)  # fmt: skip
    # pair features for unbinned contigs with hits, against every bin of their sample
    by_q = defaultdict(list)
    for (q, r), b in best.items():
        if q in unb:
            by_q[q].append((r, b, min(cov[(q, r)], qlen[q])))
    bins_of_sample = defaultdict(list)
    for k in keys:
        bins_of_sample[k[1]].append(pkey[k])
    ii, pp, xi, xc, xn, xo = [], [], [], [], [], []
    for q, hits in by_q.items():
        s = L.sample_of(q)
        for p in bins_of_sample[s]:
            rs = refs_of.get(p)
            if not rs:
                continue
            mine = [(b, c) for r, b, c in hits if r in rs]
            other = [b for r, b, c in hits if r not in rs]
            ii.append(q)
            pp.append(p)
            xi.append(max((b for b, _ in mine), default=0.0))
            xc.append(min(1.0, sum(c for _, c in mine) / qlen[q]))
            xn.append(len(mine))
            xo.append(max(other, default=0.0))
    tag = site + ("-cm2" if refs_by == "cm2" else "")
    np.savez(L.ROOT / "scratch" / "e076" / f"xs76-{tag}.npz", contig=np.array(ii), piece=np.array(pp),
             xs_ident=np.array(xi), xs_cov=np.array(xc), xs_refs=np.array(xn),
             xs_other=np.array(xo))  # fmt: skip
    summ = {"bins_with_refs": len(refs_of), "unbinned_with_hits": len(by_q), "pairs": len(ii)}
    (HERE / f"xs76-{tag}.json").write_text(json.dumps(summ, indent=1) + "\n")
    print(json.dumps(summ), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "ours")
