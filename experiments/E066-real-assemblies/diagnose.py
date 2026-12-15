"""E066 step 1: how real contigs of different samples disagree, and what linking could reach.

Truth, for diagnosis only (labels from label.py). Nothing in this folder feeds `src/binner`.

Inputs (one real-assembly site): the concatenated contigs (ids S<n>C<m>), the per-sample
`labels.tsv.gz` of label.py, and a PAF of the contigs aligned to each other across samples
(minimap2 -c --cs, self and same-sample hits dropped here).

1. **Overlaps.** Each cross-sample alignment is put in a kind by where it ends on the two
   contigs. An end is reached if fewer than `HANG` bases are left unaligned there.
   - `contained`: one contig is aligned end to end inside the other;
   - `dovetail`: the alignment runs off one end of each contig, on opposite sides;
   - `local`: it stops inside both contigs on at least one side (a repeat, a strain's
     shared stretch, a chimera, or an error too large for the aligner).
   Per kind and per pair class (`same` genome, `other` genome, `unknown`): counts, overlap
   length, substitutions and indel events per kb (from the cs tag), the share without any
   edit, and the unaligned bases left at the overlap's ends (`hang`).
2. **Reachable genomes** (E065's definition: a copy, one genome in one sample, of at least
   200 kb with at least 90% of its labelled bp in pieces of at least 1 kb), with pieces from
   - `none`: every contig alone;
   - `exact`: `binner.link` (D045's linker), run here;
   - `oracle`: every `contained` or `dovetail` alignment between two contigs of one genome,
     none between genomes. A piece's span is its contigs' bp minus the overlaps that joined
     them (exact for chains);
   - `positional` (with `--mappings`, marine): contigs placed on their genome's reference
     through their best alignment to a gold-standard contig (CAMI's mapping files give that
     contig's position), merged where two overlap by at least 31 bp, as E065 did.

Usage: python diagnose.py SITE CONTIGS LABELS_DIR PAF [--mappings DIR --label-pafs DIR]
Output: diagnose-SITE.json beside this script, and a short report on stdout.
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))

from binner import link as L  # noqa: E402

HANG = 20  # unaligned bases still counted as reaching an end
FLOOR_BP, PIECE_BP, SHARE = 200_000, 1000, 0.9
LENGTHS = (0, 100, 300, 1000, 3000, 10**9)
CS = re.compile(r"([:*+\-])([0-9]+|[a-z]+)")


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_labels(folder: Path, names: list[str]) -> tuple[np.ndarray, list[str], np.ndarray]:
    """Genome code per contig (-1 if not labelled), genome names, edits per contig."""
    where = {c: i for i, c in enumerate(names)}
    genome = np.full(len(names), -1, dtype=np.int64)
    edits = np.zeros(len(names), dtype=np.int64)
    codes: dict[str, int] = {}
    for path in sorted(folder.glob("*.labels.tsv.gz")):
        with gzip.open(path, "rt") as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                i = where.get(f[0])
                if i is None:  # a sample outside this dataset
                    continue
                edits[i] = int(f[5])
                if f[2] == "labelled":
                    genome[i] = codes.setdefault(f[3], len(codes))
    return genome, list(codes), edits


CLUSTER = 20  # differences closer than this many bases are one cluster


def cs_edits(cs: str) -> tuple[int, int, int, int]:
    """(substitutions, indel events, indel bases, clusters) of a cs string.

    Clusters: differences merged where fewer than CLUSTER bases (of the query) separate them.
    """
    subs = events = bases = clusters = 0
    pos, last = 0, -(10**9)
    for op, arg in CS.findall(cs):
        if op == ":":
            pos += int(arg)
            continue
        if pos - last >= CLUSTER:
            clusters += 1
        last = pos
        if op == "*":
            subs += 1
            pos += 1
        else:
            events += 1
            bases += len(arg)
            pos += len(arg) if op == "+" else 0
    return subs, events, bases, clusters


KINDS = ("contained", "dovetail", "local")


def overlaps(paf: Path, where: dict, sample: np.ndarray) -> dict[str, np.ndarray]:
    """Arrays q, t, kind (index into KINDS), length, subs, events, bases, hang of the
    cross-sample alignments, the longest one per pair."""
    cols = {k: [] for k in ("q", "t", "kind", "length", "subs", "events", "bases", "clusters",
                            "hang")}  # fmt: skip
    with _open(paf) as fh:
        for line in fh:
            f = line.split("\t")
            q, t = where[f[0]], where[f[5]]
            if q == t or sample[q] == sample[t]:
                continue
            ql, qs, qe = int(f[1]), int(f[2]), int(f[3])
            tl, ts, te = int(f[6]), int(f[7]), int(f[8])
            # unaligned bases left of and right of the alignment, on q's strand
            q_left, q_right = qs, ql - qe
            t_left, t_right = (tl - te, ts) if f[4] == "-" else (ts, tl - te)
            if q_left < HANG and q_right < HANG:
                kind, hang = 0, q_left + q_right
            elif t_left < HANG and t_right < HANG:
                kind, hang = 0, t_left + t_right
            elif q_left < HANG and t_right < HANG:
                kind, hang = 1, q_left + t_right
            elif q_right < HANG and t_left < HANG:
                kind, hang = 1, q_right + t_left
            else:
                kind, hang = 2, min(q_left, t_left) + min(q_right, t_right)
            cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), None)
            if cs is None:
                raise SystemExit("PAF without cs tags: run minimap2 with --cs")
            subs, events, bases, clusters = cs_edits(cs.rstrip("\n"))
            row = (q, t, kind, qe - qs, subs, events, bases, clusters, hang)
            for k, v in zip(cols, row, strict=True):
                cols[k].append(v)
    o = {k: np.array(v, dtype=np.int64) for k, v in cols.items()}
    # one alignment per pair, the longest: the others are repeats within a genome
    a, b = np.minimum(o["q"], o["t"]), np.maximum(o["q"], o["t"])
    order = np.lexsort((-o["length"], b, a))
    first = np.concatenate(
        [[True], (a[order][1:] != a[order][:-1]) | (b[order][1:] != b[order][:-1])]
    )
    return {k: v[order][first] for k, v in o.items()}


def summarise(o: dict, genome: np.ndarray) -> dict:
    out: dict = {}
    gq, gt = genome[o["q"]], genome[o["t"]]
    cls = np.where((gq < 0) | (gt < 0), 2, np.where(gq == gt, 0, 1))
    n_all = o["length"].astype(np.float64)
    edits_all = o["subs"] + o["events"]
    for k, kind in enumerate(KINDS):
        for c, name in enumerate(("same", "other", "unknown")):
            m0 = (o["kind"] == k) & (cls == c)
            if not m0.any():
                continue
            n, subs, events = n_all[m0], o["subs"][m0], o["events"][m0]
            hang, edits = o["hang"][m0], edits_all[m0]
            exact = (edits == 0) & (hang == 0)
            band = {}
            for lo, hi in zip(LENGTHS[:-1], LENGTHS[1:], strict=True):
                m = (n >= lo) & (n < hi)
                if m.any():
                    band[f"{lo}-{hi if hi < 10**9 else ''}"] = {
                        "pairs": int(m.sum()),
                        "exact_share": round(float(exact[m].mean()), 4),
                        "subs_per_kb": round(float(subs[m].sum() / n[m].sum() * 1000), 3),
                        "indels_per_kb": round(float(events[m].sum() / n[m].sum() * 1000), 3),
                    }
            div = edits / np.maximum(n, 1)
            out[f"{kind}/{name}"] = {
                "pairs": int(m0.sum()),
                "median_length": float(np.median(n)),
                "exact_share": round(float(exact.mean()), 4),
                "no_edit_share": round(float((edits == 0).mean()), 4),
                "subs_per_kb": round(float(subs.sum() / n.sum() * 1000), 3),
                "indels_per_kb": round(float(events.sum() / n.sum() * 1000), 3),
                "indel_bp_per_event": round(float(o["bases"][m0].sum() / max(events.sum(), 1)), 2),
                "clusters_per_kb": round(float(o["clusters"][m0].sum() / n.sum() * 1000), 3),
                "hang_share_nonzero": round(float((hang > 0).mean()), 4),
                "hang_quantiles": [float(x) for x in np.quantile(hang, [0.5, 0.9, 0.99])],
                "divergence_quantiles": [round(float(x), 5) for x in
                                         np.quantile(div, [0.5, 0.75, 0.9, 0.95, 0.99])],
                "by_length": band,
            }  # fmt: skip
    return out


def auc(low: np.ndarray, high: np.ndarray) -> float:
    """P(a random value of `low` < a random value of `high`), ties counting half."""
    if not len(low) or not len(high):
        return float("nan")
    allv = np.concatenate([low, high])
    ranks = np.empty(len(allv))
    order = np.argsort(allv, kind="mergesort")
    sorted_v = allv[order]
    # average ranks of ties
    first = np.concatenate([[True], sorted_v[1:] != sorted_v[:-1]])
    group = np.cumsum(first) - 1
    starts = np.flatnonzero(first)
    ends = np.concatenate([starts[1:], [len(allv)]])
    ranks[order] = ((starts + ends - 1) / 2.0)[group] + 1
    r = ranks[len(low) :].sum()
    n1, n2 = len(high), len(low)
    return float((r - n1 * (n1 + 1) / 2) / (n1 * n2))


def separation(o: dict, genome: np.ndarray, length: np.ndarray, edits: np.ndarray) -> dict:
    """How well an overlap's differences tell one genome from two, and whether errors repeat.

    For contained and dovetail overlaps of at least 300 bp between labelled contigs: the AUC
    of divergence (differences per base) and of clusters per base, same genome against other
    genomes, by overlap length. Shared errors: for same-genome overlaps, the observed
    differences against those expected if the two contigs' errors (label.py's edits per base
    against their own gold-standard contigs) were independent.
    """
    gq, gt = genome[o["q"]], genome[o["t"]]
    ok = (o["kind"] < 2) & (gq >= 0) & (gt >= 0) & (o["length"] >= 300)
    same, other = ok & (gq == gt), ok & (gq != gt)
    n = o["length"].astype(np.float64)
    div = (o["subs"] + o["events"]) / n
    clu = o["clusters"] / n
    out: dict = {"pairs_same": int(same.sum()), "pairs_other": int(other.sum())}
    for lo, hi in ((300, 1000), (1000, 3000), (3000, 10**9)):
        m = (n >= lo) & (n < hi)
        out[f"auc_divergence_{lo}"] = round(auc(div[same & m], div[other & m]), 3)
        out[f"auc_clusters_{lo}"] = round(auc(clu[same & m], clu[other & m]), 3)
    rate = edits / np.maximum(length, 1)
    expected = (rate[o["q"]] + rate[o["t"]]) * n
    observed = o["subs"] + o["events"]
    out["shared_errors_observed_over_expected"] = round(
        float(observed[same].sum() / max(expected[same].sum(), 1e-9)), 3
    )
    return out


def find(parent, i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


def oracle_pieces(o: dict, genome: np.ndarray, length: np.ndarray) -> np.ndarray:
    """Span of each contig's piece when every same-genome contained or dovetail overlap links.

    Overlaps join components longest first; a piece's span is its contigs' bp minus the
    overlaps that joined them, and at least its longest contig.
    """
    n = len(length)
    parent = np.arange(n)
    joined = np.zeros(n)
    gq, gt = genome[o["q"]], genome[o["t"]]
    use = np.flatnonzero((o["kind"] < 2) & (gq >= 0) & (gq == gt))
    for k in use[np.argsort(-o["length"][use], kind="stable")]:
        a, b = find(parent, int(o["q"][k])), find(parent, int(o["t"][k]))
        if a != b:
            parent[b] = a
            joined[a] += joined[b] + o["length"][k]
    root = np.array([find(parent, i) for i in range(n)])
    _, piece = np.unique(root, return_inverse=True)
    w = length.astype(np.float64)
    total = np.bincount(piece, w)
    removed = np.bincount(piece, np.where(root == np.arange(n), joined, 0.0))
    longest = np.zeros(len(total))
    np.maximum.at(longest, piece, w)
    return np.maximum(total - removed, longest)[piece].astype(np.int64)


def reachable(piece_span_of_contig, genome, sample, length) -> dict:
    ok = genome >= 0
    key = sample[ok].astype(np.int64) * (genome.max() + 1) + genome[ok]
    uniq, inv = np.unique(key, return_inverse=True)
    size = np.bincount(inv, length[ok].astype(np.float64))
    good = np.bincount(inv, length[ok] * (piece_span_of_contig[ok] >= PIECE_BP))
    copies = (size >= FLOOR_BP) & (good >= SHARE * size)
    genomes = set((uniq[copies] % (genome.max() + 1)).tolist())
    return {
        "copies": int(copies.sum()),
        "genomes": len(genomes),
        "copies_total": int((size >= FLOOR_BP).sum()),
    }


def positional(
    label_pafs: Path, mappings: Path, names, where, genome, genome_names, sample, length
) -> np.ndarray:
    """Span of each contig's perfect positional piece (marine)."""
    gsa = {}
    for path in sorted(mappings.glob("*.gsa_mapping.tsv.gz")):
        with gzip.open(path, "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            a, r, b, e = (
                head.index(x)
                for x in ("#anonymous_contig_id", "contig_id", "start_position", "end_position")
            )
            for line in fh:
                f = line.rstrip("\n").split("\t")
                gsa[f[a]] = (f[r], int(f[b]), int(f[e]))
    best = {}
    for path in sorted(label_pafs.glob("*.paf.gz")):
        with gzip.open(path, "rt") as fh:
            for line in fh:
                f = line.split("\t")
                i = where.get(f[0])
                if i is None or genome[i] < 0:
                    continue
                score = int(f[9])
                if score > best.get(i, (0,))[0]:
                    ref, lo, _ = gsa[f[5]]
                    best[i] = (score, ref, lo + int(f[7]), lo + int(f[8]))
    by_ref = defaultdict(list)
    for i, (_, ref, lo, hi) in best.items():
        by_ref[(int(genome[i]), ref)].append((lo, hi, i))
    span = length.astype(np.int64).copy()
    for items in by_ref.values():
        items.sort()
        group, end, lo0 = [], -1, None
        for lo, hi, i in items + [(10**18, 10**18, -1)]:
            if group and lo > end - 31:
                for j in group:
                    span[j] = end - lo0
                group, end = [], -1
            if i < 0:
                break
            if not group:
                lo0 = lo
            group.append(i)
            end = max(end, hi)
    return span


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("site")
    ap.add_argument("contigs")
    ap.add_argument("labels")
    ap.add_argument("paf")
    ap.add_argument("--mappings")
    ap.add_argument("--label-pafs")
    ap.add_argument("--threads", type=int, default=None)
    args = ap.parse_args()
    contigs = L.read_contigs(args.contigs, "C")
    names, sample, length = contigs.names, contigs.sample, contigs.length
    where = {c: i for i, c in enumerate(names)}
    genome, genome_names, edits = read_labels(Path(args.labels), names)
    lab = genome >= 0
    report: dict = {
        "site": args.site,
        "contigs": len(names),
        "bp": int(length.sum()),
        "labelled_bp_share": round(float(length[lab].sum() / length.sum()), 4),
        "edits_per_kb_vs_own_gsa": round(float(edits[lab].sum() / length[lab].sum() * 1000), 3),
    }
    o = overlaps(Path(args.paf), where, sample)
    report["overlaps"] = summarise(o, genome)
    report["separation"] = separation(o, genome, length, edits)
    exact = L.link(contigs, threads=args.threads)
    report["exact_link"] = exact.stats
    spans = {"none": length.astype(np.int64), "exact": exact.span[exact.piece]}
    spans["oracle"] = oracle_pieces(o, genome, length)
    if args.mappings:
        spans["positional"] = positional(Path(args.label_pafs), Path(args.mappings), names,
                                         where, genome, genome_names, sample, length)  # fmt: skip
    report["reachable"] = {k: reachable(v, genome, sample, length) for k, v in spans.items()}
    out = HERE / f"diagnose-{args.site}.json"
    out.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({k: report[k] for k in ("site", "labelled_bp_share", "edits_per_kb_vs_own_gsa",
                                             "reachable", "separation")}))  # fmt: skip
    for k, v in report["overlaps"].items():
        print(k, {x: v[x] for x in ("pairs", "median_length", "exact_share", "subs_per_kb",
                                     "indels_per_kb", "clusters_per_kb", "hang_share_nonzero",
                                     "divergence_quantiles")})  # fmt: skip


if __name__ == "__main__":
    main()
