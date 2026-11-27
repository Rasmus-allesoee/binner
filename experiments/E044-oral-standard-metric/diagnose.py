"""E044 diagnostics: where each tool loses genomes, and how well representations
place same-genome contigs together. Definitions are in README.md (written before
scoring).

Inputs: data/dlbinner-oral-pooled/ (from prepare.py), plus read-only from
../dl_binner the E024 features (tetranucleotide frequencies, depth, lengths) and
the E040 student embedding. Output: diagnostics.json next to this script, and
Markdown tables on stdout.

Usage: pixi run python experiments/E044-oral-standard-metric/diagnose.py
"""

from __future__ import annotations

import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from binbench.metrics import evaluate
from binbench.truth import load_truth
from binner.io import read_bins

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DATA = REPO / "data" / "dlbinner-oral-pooled"
DL = REPO.parent / "dl_binner" / "artifacts"
FEATURES = DL / "e024-inspection/20261028T193107Z/verified/work/rebound/features.npz"
EMBEDDING = (
    DL / "e040-taxonomy-and-native-reference/inspection-20261122/oral-taxonomy/restored/work/"
    "work/oral-noGLM/student-embed/embeddings.npz"
)
SHA = {
    FEATURES: "2e63033f1da4720a4e42fbb8aa8f45af2187377ba36bb5fc6aa245549e7846c5",
    EMBEDDING: "96f222c340551ae95bd3f98d1eb3f09a767b3d7df5f459cf2ab2550d7d18778c",
}
TOOLS = {  # label -> (bins file, the tool's minimum contig length)
    "E032 post": ("e032-post.tsv", 500),
    "E040 taxonomy post": ("e040-taxonomy-post.tsv", 500),
    "SemiBin2": ("semibin2-native.tsv", 2500),
    "SemiBin2 pre-reclustering": ("semibin2-prerecluster.tsv", 2500),
}
MIN_BIN_BP = 200_000
K = 10
POOL_MIN = 2500
BANDS = [(500, 1000), (1000, 2500), (2500, 5000), (5000, 10000), (10000, 50000), (50000, None)]
SHORT_SAMPLE = 10_000


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 22), b""):
            digest.update(chunk)
    return digest.hexdigest()


# --------------------------------------------------------------------------- losses


def nc_sets(report: dict) -> set[str]:
    return {
        b["majority_genome"]
        for b in report["per_bin"]
        if b["majority_genome"] and b["completeness"] > 0.9 and b["purity"] > 0.95
    }


def loss_accounting(truth, binning: dict[str, str], cutoff: int, nc: set[str], frag: set[str]):
    """Classify every fragment-required genome that is not NC by where its bp went."""
    bin_bp: dict[str, int] = defaultdict(int)
    for contig, label in binning.items():
        bin_bp[label] += truth.contig_length[contig]
    kept = {b for b, bp in bin_bp.items() if bp >= MIN_BIN_BP}
    in_bin: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    small_bp: dict[str, int] = defaultdict(int)
    for contig, label in binning.items():
        g = truth.contig_genome[contig]
        if label in kept:
            in_bin[g][label] += truth.contig_length[contig]
        else:
            small_bp[g] += truth.contig_length[contig]
    short_bp: dict[str, int] = defaultdict(int)
    for contig, g in truth.contig_genome.items():
        if truth.contig_length[contig] < cutoff:
            short_bp[g] += truth.contig_length[contig]

    classes: Counter = Counter()
    missing = Counter()  # bp of 'unbinned' genomes, by where the missing bp is
    best_fraction = {}
    for g in sorted(frag - nc):
        size = truth.genome_size[g]
        bins = in_bin.get(g, {})
        best = max(bins.values(), default=0)
        binned = sum(bins.values())
        best_fraction[g] = best / size
        if best / size > 0.9:
            classes["impure"] += 1
        elif binned / size > 0.9:
            classes["split"] += 1
        else:
            classes["unbinned"] += 1
            gap = size - binned
            missing["below cutoff"] += short_bp[g]
            missing["in bins < 200 kb"] += small_bp[g]
            missing["eligible, unassigned"] += gap - short_bp[g] - small_bp[g]
    return dict(classes), dict(missing), best_fraction


def bin_purity_profile(report: dict) -> dict:
    bins = report["per_bin"]
    total = sum(b["bp"] for b in bins)
    impure = [b for b in bins if b["purity"] < 0.9]
    return {
        "bins": len(bins),
        "bins_purity_lt_0.9": len(impure),
        "bp_share_in_bins_purity_lt_0.9": sum(b["bp"] for b in impure) / total,
        "bp_share_in_10_largest_bins": sum(sorted((b["bp"] for b in bins), reverse=True)[:10])
        / total,
    }


# --------------------------------------------------------------------------- kNN


def knn(pool: np.ndarray, queries: np.ndarray, query_index: np.ndarray | None, k: int):
    """Exact Euclidean k nearest pool rows for each query; drops the query itself."""
    sq_pool = np.einsum("ij,ij->i", pool, pool)
    out = np.empty((len(queries), k), dtype=np.int64)
    for start in range(0, len(queries), 2048):
        q = queries[start : start + 2048]
        d = sq_pool[None, :] - 2.0 * q @ pool.T  # + |q|^2, constant per row
        if query_index is not None:
            rows = np.arange(len(q))
            d[rows, query_index[start : start + 2048]] = np.inf
        part = np.argpartition(d, k, axis=1)[:, :k]
        order = np.take_along_axis(d, part, axis=1).argsort(axis=1)
        out[start : start + 2048] = np.take_along_axis(part, order, axis=1)
    return out


def main() -> None:
    for path, digest in SHA.items():
        if sha256(path) != digest:
            raise SystemExit(f"{path}: unexpected SHA-256")
    truth = load_truth(DATA / "truth.tsv")
    result: dict = {"inputs": {str(p.relative_to(DL.parent)): d for p, d in SHA.items()}}

    # ---- losses and overlap, in both scored universes
    universes = {"primary": 0, ">=2500 bp": 2500}
    nc, binnings, scored, frag_of = {}, {}, {}, {}
    for name, (fname, _) in TOOLS.items():
        binnings[name] = read_bins(DATA / "bins" / fname)
    result["universes"] = {}
    for uname, min_contig in universes.items():
        t = truth.restrict(min_contig)
        res = result["universes"][uname] = {}
        reports = {}
        for name in TOOLS:
            b = {c: x for c, x in binnings[name].items() if c in t.contig_length}
            scored[uname, name] = b
            reports[name] = evaluate(b, t, min_bin_bp=MIN_BIN_BP)
            nc[uname, name] = nc_sets(reports[name])
            assert len(nc[uname, name]) == reports[name]["nc"]
        any_report = next(iter(reports.values()))
        frag = {
            g["genome"] for g in any_report["per_genome"] if g["longest_contig_fraction"] <= 0.9
        }
        frag_of[uname] = frag
        single = set(t.genomes) - frag
        res["genomes"] = {"total": len(t.genomes), "fragment_required": len(frag)}

        print(f"\n## NC by genome class ({uname})\n")
        print("| Output | NC | single-contig-capable NC | fragment-required NC | MQ |")
        print("| --- | ---: | ---: | ---: | ---: |")
        res["nc_by_class"] = {}
        for name, rep in reports.items():
            row = {
                "nc": len(nc[uname, name]),
                "single_capable": len(nc[uname, name] & single),
                "fragment_required": len(nc[uname, name] & frag),
                "mq": rep["mq"],
            }
            res["nc_by_class"][name] = row
            print(
                f"| {name} | {row['nc']} | {row['single_capable']}/{len(single)} | "
                f"{row['fragment_required']}/{len(frag)} | {row['mq']} |"
            )

        res["overlap"] = {}
        print(f"\n## NC overlap with E040 taxonomy post ({uname})\n")
        print("| Other | genomes | both | E040 only | other only | union |")
        print("| --- | --- | ---: | ---: | ---: | ---: |")
        a = nc[uname, "E040 taxonomy post"]
        for other in ("SemiBin2", "SemiBin2 pre-reclustering"):
            b = nc[uname, other]
            for label, subset in (("single-capable", single), ("fragment-required", frag)):
                row = {
                    "both": len(a & b & subset),
                    "E040 only": len((a - b) & subset),
                    "other only": len((b - a) & subset),
                    "union": len((a | b) & subset),
                }
                res["overlap"][f"{other} | {label}"] = row
                print(
                    f"| {other} | {label} | {row['both']} | {row['E040 only']} | "
                    f"{row['other only']} | {row['union']} |"
                )

        print(f"\n## Where unrecovered fragment-required genomes went ({uname})\n")
        print(
            "| Output | impure | split | unbinned | missing bp of unbinned: below cutoff / "
            "bins < 200 kb / eligible unassigned |"
        )
        print("| --- | ---: | ---: | ---: | --- |")
        res["losses"] = {}
        for name, (_, cutoff) in TOOLS.items():
            classes, missing, _ = loss_accounting(
                t, scored[uname, name], cutoff, nc[uname, name], frag
            )
            total_missing = sum(missing.values()) or 1
            res["losses"][name] = {"classes": classes, "missing_bp": missing}
            shares = " / ".join(
                f"{missing.get(k, 0) / total_missing:.0%}"
                for k in ("below cutoff", "in bins < 200 kb", "eligible, unassigned")
            )
            print(
                f"| {name} | {classes.get('impure', 0)} | {classes.get('split', 0)} | "
                f"{classes.get('unbinned', 0)} | {shares} of {total_missing / 1e6:.0f} Mb |"
            )

        miss = set(single - nc[uname, "SemiBin2"])
        _, _, sb_best = loss_accounting(t, scored[uname, "SemiBin2"], 2500, set(), miss)
        res["semibin2_single_capable_misses"] = dict(
            Counter(
                "best bin > 90%, impure" if f > 0.9 else "best bin <= 90%" for f in sb_best.values()
            )
        )
        print(f"\nSemiBin2 single-capable misses: {res['semibin2_single_capable_misses']}")
        res["bin_purity"] = {name: bin_purity_profile(rep) for name, rep in reports.items()}
        print(json.dumps(res["bin_purity"], indent=1))

    # ---- representation diagnostic (computed once, on the >= 2,500 bp pool)
    z = np.load(FEATURES)
    e = np.load(EMBEDDING)
    ids = z["ids"]
    assert (e["ids"] == ids).all()
    lengths = z["lengths"]
    eligible = z["eligible"] & e["evidence"]
    pool_idx = np.flatnonzero(eligible & (lengths >= POOL_MIN))
    rng = np.random.default_rng(0)
    query_idx = [pool_idx]
    for lo, hi in BANDS[:2]:
        band = np.flatnonzero(eligible & (lengths >= lo) & (lengths < hi))
        query_idx.append(
            np.sort(rng.choice(band, size=min(SHORT_SAMPLE, len(band)), replace=False))
        )
    queries = np.concatenate(query_idx)  # pool first, then the short samples
    n_pool = len(pool_idx)
    genome_of = np.array([truth.contig_genome[c] for c in ids[queries]])
    genome_names, q_genome = np.unique(genome_of, return_inverse=True)
    pool_genome = q_genome[:n_pool]
    pool_count = np.bincount(pool_genome, minlength=len(genome_names))
    in_pool = np.arange(len(queries)) < n_pool
    ceiling = np.minimum(K, pool_count[q_genome] - in_pool) / K
    q_len = lengths[queries]

    def zscore(x: np.ndarray) -> np.ndarray:
        x = x.astype(np.float64)
        mu, sd = x[:n_pool].mean(0), x[:n_pool].std(0)
        return ((x - mu) / np.where(sd > 0, sd, 1.0)).astype(np.float32)

    tnf = zscore(z["tnf"][queries])
    logdepth = zscore(np.log1p(z["depth"][queries]))
    reps = {
        "E040 embedding (dl_binner)": e["features"][queries].astype(np.float32),
        "raw TNF": tnf,
        "raw log depth": logdepth,
        "raw TNF + depth": np.hstack([tnf / np.sqrt(tnf.shape[1]), logdepth / np.sqrt(10)]),
    }
    cache = REPO / "runs" / "E044-diagnostics"
    cache.mkdir(parents=True, exist_ok=True)
    rows, purity, purity_norm = {}, {}, {}
    for name, x in reps.items():
        path = cache / ("knn-" + "".join(ch if ch.isalnum() else "_" for ch in name) + ".npy")
        if path.exists():
            nbr = np.load(path)
        else:
            nbr = np.empty((len(queries), K), dtype=np.int64)
            nbr[:n_pool] = knn(x[:n_pool], x[:n_pool], np.arange(n_pool), K)
            nbr[n_pool:] = knn(x[:n_pool], x[n_pool:], None, K)
            np.save(path, nbr)
        same = pool_genome[nbr] == q_genome[:, None]
        frac, top1 = same.mean(1), same[:, 0]
        row = {}
        for lo, hi in BANDS:
            m = (q_len >= lo) & (q_len < (hi or np.inf))
            row[f"{lo}-{hi or ''}"] = {
                "n": int(m.sum()),
                "same_fraction": float(frac[m].mean()),
                "top1": float(top1[m].mean()),
                "ceiling": float(ceiling[m].mean()),
            }
        q_frag = np.isin(genome_names[q_genome], list(frag_of["primary"]))
        for label, m in (("fragment-required", in_pool & q_frag), ("other", in_pool & ~q_frag)):
            row[f">=2500 {label}"] = {
                "n": int(m.sum()),
                "same_fraction": float(frac[m].mean()),
                "top1": float(top1[m].mean()),
                "ceiling": float(ceiling[m].mean()),
            }
        rows[name] = row
        # per genome, over its pool contigs; normalised by the reachable maximum
        ok = in_pool & (ceiling > 0)
        g_n = np.bincount(q_genome[ok], minlength=len(genome_names))
        g_raw = np.bincount(q_genome[ok], weights=frac[ok], minlength=len(genome_names))
        g_norm = np.bincount(
            q_genome[ok], weights=frac[ok] / ceiling[ok], minlength=len(genome_names)
        )
        purity[name] = {genome_names[i]: g_raw[i] / g_n[i] for i in np.flatnonzero(g_n)}
        purity_norm[name] = {genome_names[i]: g_norm[i] / g_n[i] for i in np.flatnonzero(g_n)}
        print(f"kNN ready for {name}")
    result["representation"] = {"pool": n_pool, "queries": len(queries), "k": K, "bands": rows}

    print("\n## Same-genome fraction of the 10 nearest >= 2,500 bp contigs\n")
    header = list(next(iter(rows.values())))
    print("| Representation | " + " | ".join(header) + " |")
    print("| --- | " + " | ".join("---:" for _ in header) + " |")
    for name, row in rows.items():
        print(f"| {name} | " + " | ".join(f"{row[h]['same_fraction']:.3f}" for h in header) + " |")
    first = next(iter(rows.values()))
    print("| ceiling | " + " | ".join(f"{first[h]['ceiling']:.3f}" for h in header) + " |")
    print("| queries | " + " | ".join(str(first[h]["n"]) for h in header) + " |")
    print("\nTop-1 same genome:\n")
    for name, row in rows.items():
        print(f"| {name} | " + " | ".join(f"{row[h]['top1']:.3f}" for h in header) + " |")

    # ---- the verdict cross-tab: fragment-required genomes NC in SemiBin2, not in E040
    def e040_handling(uname: str, g: str) -> dict:
        b = scored[uname, "E040 taxonomy post"]
        t = truth.restrict(universes[uname])
        size = t.genome_size[g]
        bins: dict[str, int] = defaultdict(int)
        for contig, label in b.items():
            if t.contig_genome[contig] == g:
                bins[label] += t.contig_length[contig]
        big = {x: bp for x, bp in bins.items() if bp / size >= 0.05}
        return {
            "bins_holding_5pct": len(big),
            "fraction_in_any_bin": sum(bins.values()) / size,
            "best_bin_fraction": max(bins.values(), default=0) / size,
        }

    result["cross_tab"] = {}
    for uname in universes:
        frag = frag_of[uname]
        sb_only = sorted((nc[uname, "SemiBin2"] - nc[uname, "E040 taxonomy post"]) & frag)
        e40_only = sorted((nc[uname, "E040 taxonomy post"] - nc[uname, "SemiBin2"]) & frag)
        out = {"n": len(sb_only), "by_representation": {}, "genomes": {}}
        for name in reps:
            for kind, table in (("raw", purity[name]), ("normalised", purity_norm[name])):
                vals = np.array([table.get(g, np.nan) for g in sb_only])
                out["by_representation"][f"{name} | {kind}"] = {
                    ">=0.8": int(np.sum(vals >= 0.8)),
                    "<0.5": int(np.sum(vals < 0.5)),
                    "no pool pair": int(np.sum(np.isnan(vals))),
                    "median": float(np.nanmedian(vals)),
                    "median E040-only": float(
                        np.nanmedian([table.get(g, np.nan) for g in e40_only])
                    ),
                }
        for g in sb_only:
            out["genomes"][g] = {
                "pool_contigs": int(pool_count[np.searchsorted(genome_names, g)])
                if g in genome_names
                else 0,
                "e040_purity": purity["E040 embedding (dl_binner)"].get(g),
                "e040_purity_normalised": purity_norm["E040 embedding (dl_binner)"].get(g),
                **e040_handling(uname, g),
            }
        result["cross_tab"][uname] = out
        print(f"\n## {uname}: {len(sb_only)} fragment-required genomes NC in SemiBin2, not E040\n")
        print("| Representation | purity | >= 0.8 | < 0.5 | median | median, E040-only genomes |")
        print("| --- | --- | ---: | ---: | ---: | ---: |")
        for key, v in out["by_representation"].items():
            rep, kind = key.split(" | ")
            print(
                f"| {rep} | {kind} | {v['>=0.8']} | {v['<0.5']} | {v['median']:.2f} | "
                f"{v['median E040-only']:.2f} |"
            )
        gs = out["genomes"].values()
        print(
            "E040 bins holding >= 5% of each genome:",
            dict(sorted(Counter(x["bins_holding_5pct"] for x in gs).items())),
        )
        print(
            "median fraction of each genome in any E040 bin:",
            round(float(np.median([x["fraction_in_any_bin"] for x in gs])), 3),
            "| median pool contigs:",
            float(np.median([x["pool_contigs"] for x in gs])),
        )

    (HERE / "diagnostics.json").write_text(json.dumps(result, indent=1, default=float) + "\n")


if __name__ == "__main__":
    main()
