"""E070: did the default's candidate pool hold the genomes SemiBin2 recovers and the default misses?

Usage: python cand70.py CONTIGS CANDIDATES_NPZ REF_BINS REF_METRICS OUR_BINS OUR_METRICS THREADS
       OUT_JSON [TOP]

No truth. The targets are REF's (SemiBin2's) NC bins that no NC bin of OURS (the default's final
bins) holds more than half of, by bp. For each target, the TOP distinct candidates (default 5) of
the default's per-sample pool (`candidates.npz`, rebuilt with `binner.pipeline.load_pool`; split
by sample as the harness splits bins) with the highest bp F1 against it are written out and
scored by CheckM2 (the harness's runner and database, `$CHECKM2DB`). Candidates under 200 kb are
not scored.

The question it answers: is the loss in *selection* (an NC-quality candidate was in the pool
but the selection chose another, or none) or earlier, in *clustering* (no candidate close to
the genome is NC)? A candidate that is NC by CheckM2 and overlaps the target (F1 >= 0.5) counts
as found. The pooled pass's candidates are not in the file; the no-pool arm has the same NC
count, so the per-sample pool is where the default's NC bins come from.

Output: per target its sample, bp, the bp share in contigs the default can bin (>= 1 kb), the
default's best final bin (F1, CheckM2), and its top candidates (name, F1, bp, CheckM2, NC); and
counts: targets, targets with an NC candidate in the pool, by best F1.
"""

from __future__ import annotations

import heapq
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from binbench import checkm2
from binbench.metrics import split_by_sample
from binner.io import read_bins, read_fasta
from binner.pipeline import load_pool

SEP = "C"
MIN_BP = 200_000


def rows_of(path: str) -> dict[str, dict]:
    with open(path) as fh:
        return {r["bin"]: r for r in json.load(fh)["rows"]}


def main(contigs, npz_path, ref_bins, ref_metrics, our_bins, our_metrics, threads, out, top=5):
    npz = np.load(npz_path)
    ids = [str(x) for x in npz["ids"]]
    index = {c: i for i, c in enumerate(ids)}
    lengths = npz["lengths"].astype(np.int64)
    samples = npz["samples"]
    names = [str(x) for x in npz["sample_names"]]
    run = json.loads(Path(npz_path).with_name("run.json").read_text())
    pool = load_pool(npz_path, int(run["config"]["singleton_min_bp"]))
    print(f"pool: {len(pool)} candidates over {len(ids)} contigs", flush=True)

    ref = split_by_sample(read_bins(ref_bins), SEP)
    ours = split_by_sample(read_bins(our_bins), SEP)
    ref_rows, our_rows = rows_of(ref_metrics), rows_of(our_metrics)
    ref_members, our_members = defaultdict(list), defaultdict(list)
    for c, b in ref.items():
        ref_members[b].append(c)
    for c, b in ours.items():
        our_members[b].append(c)

    # contig lengths for every binned contig (REF may bin contigs under 1 kb)
    need = set(ref) | set(ours)
    clen = {}
    for name, seq in read_fasta(contigs):
        if name in need:
            clen[name] = len(seq)

    def bp(cs):
        return sum(clen[c] for c in cs)

    our_nc = {b for b, r in our_rows.items() if r["nc"]}
    targets = []
    for b, r in sorted(ref_rows.items()):
        if not r["nc"]:
            continue
        cs = ref_members[b]
        total = bp(cs)
        over = defaultdict(int)
        for c in cs:
            if c in ours:
                over[ours[c]] += clen[c]
        held = max(over.items(), key=lambda kv: kv[1]) if over else (None, 0)
        if held[0] in our_nc and held[1] > total / 2:
            continue  # shared
        # the default's final bin with the best F1 against the target
        best = None
        for ob, ov in over.items():
            f1 = 2 * ov / (total + bp(our_members[ob]))
            if best is None or f1 > best[1]:
                best = (ob, f1)
        targets.append((b, cs, total, best))
    print(f"targets: {len(targets)} of {sum(r['nc'] for r in ref_rows.values())} REF NC bins",
          flush=True)  # fmt: skip

    target_of = np.full(len(ids), -1, dtype=np.int64)
    tbp = np.zeros(len(targets))
    eligible = np.zeros(len(targets))
    for t, (_, cs, total, _) in enumerate(targets):
        tbp[t] = total
        for c in cs:
            i = index.get(c)
            if i is not None:
                target_of[i] = t
                eligible[t] += clen[c]

    heaps: list[list] = [[] for _ in targets]  # (f1, name, member rows), smallest first
    seen: list[set] = [set() for _ in targets]  # member sets already in a heap (Leiden runs repeat)
    for name, members in pool:
        t_of = target_of[members]
        if (t_of < 0).all():
            continue
        for s in np.unique(samples[members]):
            rows = members[samples[members] == s]
            t_rows = target_of[rows]
            hit = t_rows >= 0
            if not hit.any():
                continue
            size = float(lengths[rows].sum())
            if size < MIN_BP:
                continue
            u, inv = np.unique(t_rows[hit], return_inverse=True)
            ov = np.bincount(inv, lengths[rows][hit].astype(float))
            same = hash(np.sort(rows).tobytes())
            for t, o in zip(u, ov, strict=True):
                if same in seen[t]:
                    continue
                f1 = 2 * o / (size + tbp[t])
                entry = (f1, f"{name}|{names[s]}", rows)
                h = heaps[t]
                if len(h) < top or f1 > h[0][0]:
                    seen[t].add(same)
                if len(h) < top:
                    heapq.heappush(h, entry)
                elif f1 > h[0][0]:
                    heapq.heapreplace(h, entry)

    # write each distinct chosen candidate once and score them with CheckM2
    work = Path(out).with_suffix("")
    bins_dir = work / "bins"
    bins_dir.mkdir(parents=True, exist_ok=True)
    keyed, chosen = {}, {}
    for h in heaps:
        for _, cname, rows in h:
            key = checkm2.bin_key([ids[i] for i in rows])
            keyed.setdefault(key, rows)
            chosen[cname] = key
    wanted: dict[str, list[str]] = defaultdict(list)  # candidates overlap: a contig in several
    for k, rows in keyed.items():
        for i in rows:
            wanted[ids[i]].append(k)
    files = {k: open(bins_dir / f"{k}.fna", "w") for k in keyed}  # noqa: SIM115
    for name, seq in read_fasta(contigs):
        for k in wanted.get(name, ()):
            files[k].write(f">{name}\n{seq}\n")
    for fh in files.values():
        fh.close()
    print(f"CheckM2 on {len(keyed)} distinct candidates", flush=True)
    report = checkm2.run_checkm2(bins_dir, work / "checkm2", int(threads),
                                 checkm2.database_path(None))  # fmt: skip
    quality = {}
    with open(report) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(header, line.rstrip("\n").split("\t"), strict=True))
            key = r["Name"].removesuffix(".fna")
            quality[key] = (float(r["Completeness"]), float(r["Contamination"]))

    missing = set(keyed) - set(quality)
    if missing:
        raise SystemExit(f"CheckM2 reported no row for {len(missing)} candidates")

    def nc(q):
        return q[0] > 90 and q[1] < 5

    rows_out, found, found_best = [], 0, 0
    by_f1 = defaultdict(lambda: [0, 0])
    for t, (b, _, total, best) in enumerate(targets):
        cands = sorted(heaps[t], reverse=True)
        cand_rows = []
        for f1, cname, rows in cands:
            q = quality[chosen[cname]]
            cand_rows.append(
                {"name": cname, "f1": round(f1, 4), "bp": int(lengths[rows].sum()),
                 "completeness": q[0], "contamination": q[1], "nc": nc(q)}
            )  # fmt: skip
        hit = any(c["nc"] and c["f1"] >= 0.5 for c in cand_rows)
        found += hit
        found_best += bool(cand_rows) and cand_rows[0]["nc"]
        top_f1 = cand_rows[0]["f1"] if cand_rows else 0.0
        bucket = next(
            (name for floor, name in ((0.9, ">=0.9"), (0.7, "0.7-0.9"), (0.5, "0.5-0.7"))
             if top_f1 >= floor), "<0.5"
        )  # fmt: skip
        by_f1[bucket][0] += 1
        by_f1[bucket][1] += hit
        ours_best = None
        if best is not None:
            r = our_rows.get(best[0])
            ours_best = {"bin": best[0], "f1": round(best[1], 4),
                         "completeness": r["completeness"] if r else None,
                         "contamination": r["contamination"] if r else None}  # fmt: skip
        rows_out.append(
            {"target": b, "sample": ref_rows[b].get("sample"), "bp": int(total),
             "eligible_share": round(eligible[t] / total, 4),
             "ref": {k: ref_rows[b][k] for k in ("completeness", "contamination")},
             "ours_best": ours_best, "candidates": cand_rows, "found": hit}
        )  # fmt: skip
    summary = {
        "ref_nc": sum(r["nc"] for r in ref_rows.values()),
        "targets": len(targets),
        "nc_candidate_in_pool": found,
        "best_f1_candidate_nc": found_best,
        "by_best_f1": {k: {"targets": v[0], "found": v[1]} for k, v in sorted(by_f1.items())},
        "top": top,
        "candidates_scored": len(keyed),
    }
    print(json.dumps(summary, indent=1))
    with open(out, "w") as fh:
        json.dump({"summary": summary, "targets": rows_out}, fh, indent=1)


if __name__ == "__main__":
    if len(sys.argv) not in (9, 10):
        sys.exit(__doc__)
    os.environ.setdefault("PYTHONHASHSEED", "0")
    main(*sys.argv[1:9], *(int(x) for x in sys.argv[9:]))
