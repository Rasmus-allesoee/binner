"""E045: truth-free marker-based selection over a pool of candidate bins.

Two selectors are re-implemented from their sources and run with their defaults:

- `dastool`: DAS Tool 1.1 (agent_context/tools_repo/DAS_Tool-master/src/DAS_Tool.R,
  `cherry_pick` and `score_bins`). Bin score = unique/n - 0.6 * duplicated/unique
  - 0.5 * additional/n. Repeatedly take the best bin (score, contig N50, size),
  output it if its score >= 0.5, remove its contigs from every other bin and
  rescore them. Stop when the best score is <= 0 or after 11 picks below 0.5.
  Bins without markers are never scored.
- `binette`: Binette 1.x (agent_context/tools_repo/Binette-main/binette/
  bin_manager.py). Add intersection, difference and union bins over every set
  of mutually overlapping input bins (completeness >= 40 and size >= 200 kb for
  intersections and differences, contamination <= 10 and size <= 10 Mb for
  unions, results 200 kb-10 Mb). Score = completeness - 2 * contamination. Keep
  bins with completeness >= 40 and contamination <= 10, sort by (score, N50,
  original first), and take bins greedily, discarding every bin that overlaps
  a taken one.

Deviation from both tools: completeness and contamination come from one panel,
SemiBin2's 107 bacterial single-copy families (n = 107), not DAS Tool's 51
bacterial + 38 archaeal sets or Binette's CheckM2. Completeness = families
present / 107; contamination = extra copies / 107 (CheckM-style).

Marker copies (README.md, "Marker counting"):
- one copy per (gene, family): several domains of one protein are one copy;
- two partial copies of a family on different contigs of a bin whose HMM
  intervals overlap by at most 10% of the HMM length count as one gene split
  across contigs (disabled with --no-merge-split-genes).

Inputs (all truth-free): the four bin TSVs in data/dlbinner-oral-pooled/bins/,
contig lengths from dl_binner's E024 features, and dl_binner's Oral marker
evidence (quality-evidence.json plus the domain cache for HMM coordinates),
each checked against its SHA-256. Outputs in runs/E045-marker-selection/:
`<pool>-<method>[-nomerge].tsv` (contig_id, bin_id), `<pool>-candidates.tsv`
(marker quality of every input bin) and `<pool>-<method>[-nomerge].json`
(selected bins with their marker quality, counts and runtime).

Usage: pixi run python experiments/E045-marker-selection/marker_select.py --pool primary
"""

from __future__ import annotations

import argparse
import hashlib
import heapq
import json
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from binner.io import read_bins

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BINS = REPO / "data" / "dlbinner-oral-pooled" / "bins"
OUT = REPO / "runs" / "E045-marker-selection"
DL = REPO.parent / "dl_binner" / "artifacts"
FEATURES = DL / "e024-inspection/20261028T193107Z/verified/work/rebound/features.npz"
MARKERS = DL / "e014-multiview-reconstruction/inspection-20261019/verified/work"
EVIDENCE = MARKERS / "units/oral-dev5/refine/quality-evidence.json"
DOMAINS = MARKERS / "shared/oral-markers/domains.json"
ASSET = MARKERS / "shared/oral-markers/asset.json"
SHA = {
    FEATURES: "2e63033f1da4720a4e42fbb8aa8f45af2187377ba36bb5fc6aa245549e7846c5",
    EVIDENCE: "e8d44c1dc18ea9f55e70548fb4de01581c4639834e87db720134e43c2127b8f1",
    DOMAINS: "55317c8c03ba8e66de174237a1af55e938908c0dcdfb38171b9140992e522203",
    ASSET: "d1898ef92fa992881103cd19de2be6066db38917cb3be2e3ece86d35035692b3",
}
OUTPUTS = {
    "E032": "e032-post.tsv",
    "E040": "e040-taxonomy-post.tsv",
    "SB": "semibin2-native.tsv",
    "SBpre": "semibin2-prerecluster.tsv",
}
POOLS = {"primary": ("E032", "SB", "SBpre"), "secondary": ("E040", "SB", "SBpre")}
SPLIT_OVERLAP = 0.10  # max HMM overlap (fraction of HMM length) for split-gene fragments

DASTOOL = {
    "score_threshold": 0.5,
    "duplicate_penalty": 0.6,
    "megabin_penalty": 0.5,
    "max_iter_post_threshold": 10,
}
BINETTE = {
    "contamination_weight": 2.0,
    "min_completeness": 40.0,
    "max_contamination": 10.0,
    "min_length": 200_000,
    "max_length": 10_000_000,
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 22), b""):
            digest.update(chunk)
    return digest.hexdigest()


@dataclass(frozen=True)
class Copy:
    """One marker gene copy on a contig."""

    family: str
    gene: str
    contig: int
    partial: bool
    hmm_from: int
    hmm_to: int
    hmm_length: int


class Markers:
    """Per-contig marker copies and CheckM-style quality of a contig set."""

    def __init__(self, copies: dict[int, list[Copy]], panel: int, merge_split: bool):
        self.copies = copies
        self.contigs = frozenset(copies)
        self.panel = panel
        self.merge_split = merge_split

    def counts(self, contigs: set[int] | frozenset[int]) -> tuple[dict[str, int], int]:
        """Copies per family in a contig set, and how many split-gene merges were made."""
        by_family: dict[str, list[Copy]] = defaultdict(list)
        for c in contigs & self.contigs:
            for copy in self.copies[c]:
                by_family[copy.family].append(copy)
        counts, merges = {}, 0
        for family, copies in by_family.items():
            whole = sum(not x.partial for x in copies)
            parts = sorted((x for x in copies if x.partial), key=lambda x: (x.hmm_from, x.gene))
            if not self.merge_split:
                counts[family] = whole + len(parts)
                continue
            used = [False] * len(parts)
            n = whole
            for i, a in enumerate(parts):
                if used[i]:
                    continue
                used[i] = True
                n += 1
                for j in range(i + 1, len(parts)):
                    b = parts[j]
                    overlap = min(a.hmm_to, b.hmm_to) - max(a.hmm_from, b.hmm_from) + 1
                    if (
                        not used[j]
                        and b.contig != a.contig
                        and overlap <= SPLIT_OVERLAP * a.hmm_length
                    ):
                        used[j] = True
                        merges += 1
                        break
            counts[family] = n
        return counts, merges

    def quality(self, contigs) -> dict:
        counts, merges = self.counts(contigs)
        unique = len(counts)
        extra = sum(v - 1 for v in counts.values())
        return {
            "unique": unique,
            "duplicated": sum(1 for v in counts.values() if v > 1),
            "extra": extra,
            "completeness": 100.0 * unique / self.panel,
            "contamination": 100.0 * extra / self.panel,
            "split_merges": merges,
        }


def load_markers(index: dict[str, int], merge_split: bool) -> Markers:
    """Read dl_binner's Oral marker evidence into per-contig copies."""
    evidence = json.loads(EVIDENCE.read_text())
    alias = json.loads(ASSET.read_text())["families"]  # profile -> canonical family
    spans: dict[tuple[str, str], list[int]] = {}
    for d in json.loads(DOMAINS.read_text()):
        key = (d["gene"], alias[d["marker"]])
        lo, hi = spans.get(key, (d["hmm_from"], d["hmm_to"], d["hmm_length"]))[:2]
        spans[key] = [min(lo, d["hmm_from"]), max(hi, d["hmm_to"]), d["hmm_length"]]
    loci: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for locus in evidence["loci"]:  # ambiguous multi-family genes are already excluded
        loci[(locus["gene"], locus["family"])].append(locus)
    copies: dict[int, list[Copy]] = defaultdict(list)
    for (gene, family), group in loci.items():
        contigs = {x["contig"] for x in group}
        assert len(contigs) == 1, (gene, family)
        lo, hi, length = spans[(gene, family)]
        contig = index[group[0]["contig"]]
        copies[contig].append(
            Copy(family, gene, contig, any(x["partial"] for x in group), lo, hi, length)
        )
    return Markers(dict(copies), int(evidence["panel_size"]), merge_split)


def n50(lengths: np.ndarray) -> int:
    values = np.sort(lengths)[::-1]
    cumulative = np.cumsum(values)
    return int(values[np.searchsorted(cumulative, cumulative[-1] / 2, side="right")])


# --------------------------------------------------------------------------- DAS Tool


def dastool_score(q: dict, panel: int, p: dict) -> float:
    return (
        q["unique"] / panel
        - p["duplicate_penalty"] * q["duplicated"] / q["unique"]
        - p["megabin_penalty"] * q["extra"] / panel
    )


def dastool(bins: dict[str, set[int]], markers: Markers, lengths: np.ndarray, p=DASTOOL):
    """DAS Tool's cherry_pick: iterative selection with trimming of overlapping bins."""
    live = {name: set(contigs) for name, contigs in bins.items()}
    owners: dict[int, set[str]] = defaultdict(set)
    for name, contigs in live.items():
        for c in contigs:
            owners[c].add(name)
    trimmed: set[str] = set()
    evals: dict[str, dict] = {}
    version: dict[str, int] = defaultdict(int)
    heap: list = []

    def rescore(name: str) -> None:
        version[name] += 1
        evals.pop(name, None)
        contigs = live.get(name)
        if not contigs:
            return
        q = markers.quality(contigs)
        if q["unique"] == 0:  # DAS Tool only scores bins that carry markers
            return
        ls = lengths[np.fromiter(contigs, dtype=np.int64)]
        e = dict(q, score=dastool_score(q, markers.panel, p), n50=n50(ls), size=int(ls.sum()))
        evals[name] = e
        heapq.heappush(heap, (-e["score"], -e["n50"], -e["size"], name, version[name]))

    for name in live:
        rescore(name)
    initial = {name: dict(e) for name, e in evals.items()}
    selected, below, post = [], 0, 0
    while heap:
        _, _, _, name, v = heapq.heappop(heap)
        if v != version[name] or name not in evals:
            continue
        top = evals[name]
        if not (
            top["score"] > min(0.0, p["score_threshold"]) and post <= p["max_iter_post_threshold"]
        ):
            break
        contigs = live.pop(name)
        if top["score"] >= p["score_threshold"]:
            selected.append((name, contigs, dict(top, trimmed=name in trimmed)))
        else:
            post += 1
            below += 1
        affected = set().union(*(owners[c] for c in contigs)) - {name}
        for c in contigs:
            owners[c] = set()
        evals.pop(name, None)
        version[name] += 1
        for other in affected:
            live[other] -= contigs
            trimmed.add(other)
            rescore(other)
    return selected, initial, {"picks_below_threshold": below}


# --------------------------------------------------------------------------- Binette


def binette_score(q: dict, p: dict) -> float:
    return q["completeness"] - p["contamination_weight"] * q["contamination"]


def binette(bins: dict[str, set[int]], markers: Markers, lengths: np.ndarray, p=BINETTE):
    """Binette: intermediate bins from overlapping inputs, then greedy selection."""

    def describe(contigs: frozenset[int], original: bool, name: str) -> dict:
        q = markers.quality(contigs)
        ls = lengths[np.fromiter(contigs, dtype=np.int64)]
        return dict(
            q,
            score=binette_score(q, p),
            n50=n50(ls),
            size=int(ls.sum()),
            original=original,
            name=name,
        )

    originals: dict[frozenset[int], dict] = {}
    for name in sorted(bins):
        key = frozenset(bins[name])
        if key and key not in originals:
            originals[key] = describe(key, True, name)
    keys = list(originals)
    owners: dict[int, list[int]] = defaultdict(list)
    for i, key in enumerate(keys):
        for c in key:
            owners[c].append(i)
    neighbours: dict[int, set[int]] = defaultdict(set)
    for members in owners.values():
        for a in members:
            neighbours[a].update(m for m in members if m != a)
    # Maximal cliques of the overlap graph, all subsets of size >= 2. Input sets
    # are partitions, so cliques have at most one bin per set; pairs and
    # triangles cover every subset that networkx.find_cliques would yield.
    combos: set[tuple[int, ...]] = set()
    for a, ns in neighbours.items():
        for b in ns:
            if a < b:
                combos.add((a, b))
                for c in ns & neighbours[b]:
                    if c > b:
                        combos.add((a, b, c))

    def length(contigs) -> int:
        return int(lengths[np.fromiter(contigs, dtype=np.int64)].sum())

    created: dict[frozenset[int], str] = {}
    discarded: set[frozenset[int]] = set()
    counts = defaultdict(int)

    def offer(contigs: frozenset[int], kind: str, name: str) -> None:
        if not contigs or contigs in originals or contigs in created or contigs in discarded:
            return
        if p["min_length"] <= length(contigs) <= p["max_length"]:
            created[contigs] = name
            counts[kind] += 1
        else:
            discarded.add(contigs)
            counts[kind + "_size_discarded"] += 1

    for combo in sorted(combos):
        group = [(keys[i], originals[keys[i]]) for i in combo]
        tag = "+".join(info["name"] for _, info in group)
        if all(
            i["completeness"] >= p["min_completeness"] and i["size"] >= p["min_length"]
            for _, i in group
        ):
            offer(frozenset.intersection(*(k for k, _ in group)), "intersection", f"inter({tag})")
        for k, info in group:
            if info["completeness"] >= p["min_completeness"] and info["size"] >= p["min_length"]:
                rest = frozenset().union(*(k2 for k2, _ in group if k2 is not k))
                offer(k - rest, "difference", f"diff({info['name']}|{tag})")
        if all(
            i["contamination"] <= p["max_contamination"] and i["size"] <= p["max_length"]
            for _, i in group
        ):
            offer(frozenset().union(*(k for k, _ in group)), "union", f"union({tag})")

    every = dict(originals)
    for contigs, name in created.items():
        every[contigs] = describe(contigs, False, name)
    good = {
        k: v
        for k, v in every.items()
        if v["completeness"] >= p["min_completeness"]
        and v["contamination"] <= p["max_contamination"]
    }
    order = sorted(
        good,
        key=lambda k: (
            -good[k]["score"],
            -good[k]["n50"],
            not good[k]["original"],
            good[k]["name"],
        ),
    )
    holders: dict[int, set[frozenset[int]]] = defaultdict(set)
    for k in good:
        for c in k:
            holders[c].add(k)
    taken, gone = [], set()
    for k in order:
        if k in gone:
            continue
        taken.append((good[k]["name"], set(k), good[k]))
        for c in k:
            gone |= holders[c]
    initial = {v["name"]: v for v in originals.values()}
    stats = dict(
        counts, combinations=len(combos), intermediate_bins=len(created), eligible_bins=len(good)
    )
    return taken, initial, stats


# --------------------------------------------------------------------------- main


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--pool", choices=sorted(POOLS), required=True)
    parser.add_argument("--method", choices=("dastool", "binette"), action="append")
    parser.add_argument("--no-merge-split-genes", action="store_true")
    args = parser.parse_args()
    for path, expected in SHA.items():
        if sha256(path) != expected:
            raise SystemExit(f"checksum mismatch: {path}")
    OUT.mkdir(parents=True, exist_ok=True)

    features = np.load(FEATURES)
    ids = [str(x) for x in features["ids"]]
    lengths = features["lengths"].astype(np.int64)
    index = {c: i for i, c in enumerate(ids)}
    markers = load_markers(index, merge_split=not args.no_merge_split_genes)

    bins: dict[str, set[int]] = {}
    for output in POOLS[args.pool]:
        members: dict[str, set[int]] = defaultdict(set)
        for contig, label in read_bins(BINS / OUTPUTS[output]).items():
            members[f"{output}:{label}"].add(index[contig])
        bins.update(members)

    suffix = "-nomerge" if args.no_merge_split_genes else ""
    for method in args.method or ("dastool", "binette"):
        start = time.perf_counter()
        run = dastool if method == "dastool" else binette
        selected, initial, stats = run(bins, markers, lengths)
        seconds = time.perf_counter() - start
        stem = f"{args.pool}-{method}{suffix}"
        with open(OUT / f"{stem}.tsv", "w") as handle:
            handle.write("contig_id\tbin_id\n")
            for name, contigs, _ in selected:
                for c in sorted(contigs):
                    handle.write(f"{ids[c]}\t{name}\n")
        if not suffix:
            with open(OUT / f"{args.pool}-candidates-{method}.tsv", "w") as handle:
                cols = (
                    "unique",
                    "duplicated",
                    "extra",
                    "completeness",
                    "contamination",
                    "split_merges",
                    "score",
                    "n50",
                    "size",
                )
                handle.write("bin\t" + "\t".join(cols) + "\n")
                for name in sorted(initial):
                    handle.write(
                        name + "\t" + "\t".join(str(initial[name][c]) for c in cols) + "\n"
                    )
        summary = {
            "pool": args.pool,
            "inputs": list(POOLS[args.pool]),
            "method": method,
            "parameters": DASTOOL if method == "dastool" else BINETTE,
            "merge_split_genes": not args.no_merge_split_genes,
            "input_bins": len(bins),
            "scored_input_bins": len(initial),
            "selected_bins": len(selected),
            "selected_bp": int(sum(lengths[list(c)].sum() for _, c, _ in selected)),
            "selected_from": dict(
                Counter(n.split("(")[0] if "(" in n else n.split(":")[0] for n, _, _ in selected)
            ),
            "split_merges_in_selected": sum(q["split_merges"] for _, _, q in selected),
            "seconds": round(seconds, 1),
            **stats,
            "bins": [
                {k: v for k, v in q.items() if k != "name"} | {"bin": n, "contigs": len(c)}
                for n, c, q in selected
            ],
        }
        (OUT / f"{stem}.json").write_text(json.dumps(summary, indent=1) + "\n")
        print(stem, {k: v for k, v in summary.items() if k != "bins"})


if __name__ == "__main__":
    main()
