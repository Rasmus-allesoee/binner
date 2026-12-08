"""E060 prototype: equivalence classes of tied placements from SAM with secondary alignments.

A slow, plain-Python reference for `binner depth`'s parser (step 1 on the Mac). It reads
one sample's SAM (strobealign 0.20 with `-N -1`; reads paired, interleaved) and writes the
classes in E057's format, so E058's Rust `asm-em` can make plain, asm-split and asm-em
depths from them:
- a gzipped TSV, one line per class: mate-1 bases, mate-2 bases, the class's placements
  as contig indices `c1,c2,c1,c2,...` (reference order of the SAM header), sorted;
- a single read, or a mate placed alone, is `c,c` with mate-2 bases 0.

Rules (the definition `binner depth` implements):
- records with FLAG 0x4 (unmapped) or 0x800 (supplementary) are ignored;
- a template's records are consecutive (same QNAME). A placement is a mate-1 record and
  the mate-2 record it names (RNEXT/PNEXT), or one mapped mate whose mate is unmapped;
- a placement's score is the sum of its mates' AS; the template keeps the placements with
  the best score (ties by alignment score);
- bases are each mate's read length (SEQ of its primary record, else the CIGAR's query
  length);
- if every kept placement has both mates in one assembly (the contig name's prefix before
  the separator), the template is one pair class with bases (b1, b2). Otherwise each mate
  becomes a single-read class over its own kept placements (as strobealign's `--aemb` does
  for reads it does not pair).

Statistics go to a JSON file: templates, records, placements per template, how often the
cap -M binds (templates with exactly CAP kept placements), and split templates.

Usage: python sam_classes.py SAM OUT.classes.tsv.gz STATS.json [--cap 100] [--separator C]
"""

from __future__ import annotations

import argparse
import collections
import gzip
import json
import re
import sys
import time

CIGAR = re.compile(rb"(\d+)([MIDNSHP=X])")


def query_length(cigar: bytes) -> int:
    return sum(int(n) for n, op in CIGAR.findall(cigar) if op in b"MIS=X")


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("sam")
    p.add_argument("out")
    p.add_argument("stats")
    p.add_argument("--cap", type=int, default=100)
    p.add_argument("--separator", default="C")
    a = p.parse_args()
    t0 = time.perf_counter()
    index: dict[bytes, int] = {}
    assembly: list[int] = []
    asm_of_prefix: dict[bytes, int] = {}
    sep = a.separator.encode()
    classes: dict[tuple, list[float]] = collections.defaultdict(lambda: [0.0, 0.0])
    st = collections.Counter()
    per_template = collections.Counter()

    def flush(recs: list) -> None:
        if not recs:
            return
        st["templates"] += 1
        length = {1: 0, 2: 0}
        mapped = []
        for flag, rname, pos, cigar, rnext, pnext, seq, score in recs:
            mate = 2 if flag & 0x80 else 1
            if not flag & 0x100 and not flag & 0x800:
                length[mate] = len(seq) if seq != b"*" else query_length(cigar)
            if flag & 0x4 or flag & 0x800:
                continue
            mapped.append((mate, flag, rname, pos, rnext, pnext, score, cigar))
        if not mapped:
            st["unmapped_templates"] += 1
            return
        for m in (1, 2):
            if length[m] == 0:  # no primary record seen: fall back to a mapped record's CIGAR
                length[m] = next((query_length(r[7]) for r in mapped if r[0] == m), 0)
        # Pair the mates: a mate-1 record with the mate-2 record at its RNEXT/PNEXT.
        mate2 = {}
        for r in mapped:
            if r[0] == 2:
                mate2.setdefault((r[2], r[3], r[4] if r[4] != b"=" else r[2], r[5]), []).append(r)
        placements = []  # (score, c1 or -1, c2 or -1)
        used2 = set()
        for r in mapped:
            if r[0] != 1:
                continue
            nxt = r[4] if r[4] != b"=" else r[2]
            key = (nxt, r[5], r[2], r[3])
            partner = None
            if not r[1] & 0x8 and key in mate2:
                for cand in mate2[key]:
                    if id(cand) not in used2:
                        partner = cand
                        used2.add(id(cand))
                        break
            if partner is None:
                placements.append((r[6], index[r[2]], -1))
            else:
                placements.append((r[6] + partner[6], index[r[2]], index[partner[2]]))
        for r in mapped:
            if r[0] == 2 and id(r) not in used2:
                placements.append((r[6], -1, index[r[2]]))
        best = max(s for s, _, _ in placements)
        kept = [(c1, c2) for s, c1, c2 in placements if s == best]
        per_template[min(len(kept), a.cap + 1)] += 1
        st["placements"] += len(kept)
        st["dropped_lower_score"] += len(placements) - len(kept)
        if len(kept) >= a.cap:
            st["cap_reached"] += 1
        pair = all(c1 >= 0 and c2 >= 0 and assembly[c1] == assembly[c2] for c1, c2 in kept)
        if pair:
            key = tuple(sorted(kept))
            e = classes[key]
            e[0] += length[1]
            e[1] += length[2]
        else:
            st["split_templates"] += 1
            for side, m in ((0, 1), (1, 2)):
                cs = sorted(p[side] for p in kept if p[side] >= 0)
                if cs:
                    key = tuple((c, c) for c in cs)
                    classes[key][0] += length[m]

    prev = None
    recs: list = []
    with open(a.sam, "rb") as fh:
        for line in fh:
            if line.startswith(b"@"):
                if line.startswith(b"@SQ"):
                    f = dict(x.split(b":", 1) for x in line.rstrip(b"\n").split(b"\t")[1:])
                    name = f[b"SN"]
                    prefix = name.split(sep, 1)[0] if sep in name else name
                    index[name] = len(index)
                    assembly.append(asm_of_prefix.setdefault(prefix, len(asm_of_prefix)))
                continue
            f = line.rstrip(b"\n").split(b"\t")
            st["records"] += 1
            if f[0] != prev:
                flush(recs)
                recs = []
                prev = f[0]
            score = 0
            for tag in f[11:]:
                if tag.startswith(b"AS:i:"):
                    score = int(tag[5:])
                    break
            recs.append((int(f[1]), f[2], int(f[3]), f[5], f[6], int(f[7]), f[9], score))
    flush(recs)
    with gzip.open(a.out, "wt", compresslevel=3) as out:
        for key, (b1, b2) in classes.items():
            out.write(f"{b1:g}\t{b2:g}\t{','.join(f'{c1},{c2}' for c1, c2 in key)}\n")
    st["classes"] = len(classes)
    st["seconds"] = round(time.perf_counter() - t0, 1)
    out = dict(st) | {"kept_per_template": dict(sorted(per_template.items()))}
    with open(a.stats, "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "kept_per_template"}), file=sys.stderr)


if __name__ == "__main__":
    main()
