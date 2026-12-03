"""E051 diagnostics: v0's multi-split pools, by genome, against the MAM targets and SemiBin2.

Truth is used here, after the scored runs, on dev sites only. Nothing in this
file feeds `src/binner`.

For each site, from the latest run of each E051 setting (labels `E051-sc`,
`E051-sc-noseeds`, `E051-cs`; run folders under `runs/<id>/`), the site's truth
and the marker cache the runs wrote (`runs/cache/`):

1. *Depth route.* Samples S6 (Oral), S0 (Gastrointestinal) and S1 (Skin) are
   the MAM targets' assemblies. Their NC genome-sample pairs here against the
   MAM target runs of the same code (`E051-mam-check`, identical to E050's
   bins): same assembly, but depth from the concatenation instead of from every
   sample mapped to that one assembly.
2. *Settings by genome.* The distinct NC genomes of every setting and of
   SemiBin2 (E047), and the genomes only one of SC and CS recovers, or only
   one of the chosen setting and SemiBin2, split by fragment class (some NC
   copy of the genome is fragment-required) and by sample presence (how many
   samples hold at least `min_bin_bp` of it).
3. *Offline selection* (DAS Tool per sample with the run's own parameters, as
   the pipeline does). Each setting's own pool must give its run's bins
   exactly. Then: the union of the SC and CS pools; and, for the chosen
   setting, its pool without the long-contig groups and with DAS Tool's N50
   tie-break (E050's attribution).
4. *Ceiling* of the chosen setting's pool, per sample (genomes keyed by
   sample): genome-sample pairs some candidate recovers as NC (union); the most
   distinct genomes, and the most pairs, that disjoint whole candidates can
   recover (exact integer programmes); and what selection took.
5. *Loss classes* of reachable pairs (the sample's eligible contigs hold over
   90% of its copy and at least `min_bin_bp`) that no candidate recovers, as
   E050 classed them: never together (no candidate holds 90% of the copy),
   split by the median eligible contig (long >= 100 kb, short < 10 kb, else
   mid); or together but contaminated, split into twins (mixed mostly with a
   genome whose TNF centre is closer than a quarter of its spread) and the
   rest. Long-contig losses whose long contigs share a marker family (so
   E050's group cannot-links block them) are counted separately.

Usage: pixi run python experiments/E051-multisplit/diagnostics.py [--sites ...] [--chosen sc]
Output: diagnostics.json next to this script, and Markdown on stdout.
"""

from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

from binbench.datasets import cache_dir, load_registry, refs_dir, runs_dir
from binbench.metrics import evaluate
from binbench.runlog import read_runs
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.cluster import standardize
from binner.features import kmer_frequencies
from binner.io import read_bins, read_fasta
from binner.markers import PANELS, _read_cache, load_panel, reference_path
from binner.multisplit import pool_by_sample
from binner.pipeline import Config, load_pool
from binner.select import DasToolParams, dastool

HERE = Path(__file__).resolve().parent
SITES = ("cami2-gastrointestinal", "cami2-skin", "cami2-oral")
SETTINGS = ("sc", "sc-noseeds", "cs")
MAM = {
    "cami2-oral": ("S6", "cami2-oral-mam-s6"),
    "cami2-gastrointestinal": ("S0", "cami2-gastrointestinal-mam-s0"),
    "cami2-skin": ("S1", "cami2-skin-mam-s1"),
}
SEMIBIN2 = {  # E047, split depth
    "cami2-oral": "20261130T070744Z-2ea7ca",
    "cami2-gastrointestinal": "20261130T120351Z-ddeff6",
    "cami2-skin": "20261130T120413Z-0656dd",
}
NC_COMPLETENESS, NC_CONTAMINATION = 0.9, 0.05
LONG_MEDIAN, SHORT_MEDIAN = 100_000, 10_000
TWIN_FRACTION = 0.25
SEPARATOR = "C"


# --- runs and pools --------------------------------------------------------------


def latest(ds_id: str, label: str) -> dict | None:
    records = [r for r in read_runs() if r["dataset"] == ds_id and r.get("label") == label]
    return records[-1] if records else None


def nc_pairs(report: dict) -> dict[tuple[str, str], str]:
    """(sample, genome) -> bin, for every NC bin of a multi-split report."""
    return {
        (b["sample"], b["majority_genome"]): b["bin"]
        for b in report["per_bin"]
        if b["majority_genome"]
        and b["completeness"] > NC_COMPLETENESS
        and 1.0 - b["purity"] < NC_CONTAMINATION
    }


class Run:
    """One logged E051 run: its config, candidates file, pool and report."""

    def __init__(self, record: dict):
        self.record = record
        self.dir = runs_dir() / record["run_id"] / "binner"
        self.config = Config.from_yaml(record["config"]["path"])
        if self.config.digest() != record["config"]["digest"]:
            raise SystemExit(f"{record['run_id']}: config changed since the run")
        self.npz = np.load(self.dir / "candidates.npz")
        self.ids = [str(c) for c in self.npz["ids"]]
        self.lengths = self.npz["lengths"]
        self.samples = self.npz["samples"]
        self.sample_names = [str(s) for s in self.npz["sample_names"]]
        self.report = json.loads((runs_dir() / record["run_id"] / "metrics.json").read_text())

    def pool(self, prefix: str = "") -> list[tuple[str, np.ndarray]]:
        pool = load_pool(self.dir / "candidates.npz", self.config.singleton_min_bp)
        return [(prefix + name, members) for name, members in pool]

    def params(self, **changes) -> DasToolParams:
        return DasToolParams(**{**self.config.dastool_params().__dict__, **changes})


def marker_counts(run: Run) -> sparse.csr_matrix:
    """The run's marker table, read from the cache file it wrote."""
    key = run.record["binner_stats"]["markers"]["cache_key"]
    path = cache_dir() / f"markers-{key}.tsv"
    with open(path) as fh:
        full = fh.readline().rstrip("\n").split("key=", 1)[1]
    panel = PANELS[run.config.markers]
    families = load_panel(panel, reference_path(panel, refs_dir())).families
    found = _read_cache(path, full, run.ids, families)
    if found is None:
        raise SystemExit(f"{path}: not the marker table of {run.record['run_id']}")
    contig, family = found
    data = np.ones(len(contig), dtype=np.int32)
    return sparse.csr_matrix((data, (contig, family)), shape=(len(run.ids), len(families)))


def select(run: Run, pool, counts, params: DasToolParams) -> tuple[dict, dict]:
    """DAS Tool per sample, as the pipeline does: binning and each bin's source candidate."""
    binning, source, k = {}, {}, 0
    for part in pool_by_sample(pool, run.samples, len(run.sample_names)):
        chosen, _ = dastool(part, counts, run.lengths, params)
        for s in chosen:
            if s.size < run.config.min_bin_bp:
                continue
            k += 1
            label = f"bin_{k:05d}"
            for i in s.contigs:
                binning[run.ids[i]] = label
            source[label] = s.name
    return binning, source


def score(binning: dict, truth, min_bin_bp: int) -> dict:
    return evaluate(binning, truth, min_bin_bp=min_bin_bp, split_separator=SEPARATOR)


def summary(pairs: dict | set) -> dict:
    pairs = set(pairs)
    return {"nc": len({g for _, g in pairs}), "nc_pairs": len(pairs)}


# --- genome classes ----------------------------------------------------------------


def genome_classes(truth, min_bin_bp: int) -> tuple[dict, dict]:
    """Per (sample, genome) copy: size, longest-contig fraction; per genome: presence."""
    size, longest = defaultdict(int), defaultdict(int)
    for contig, g in truth.contig_genome.items():
        if g == UNKNOWN_GENOME:
            continue
        key = (contig.split(SEPARATOR, 1)[0], g)
        length = truth.contig_length[contig]
        size[key] += length
        longest[key] = max(longest[key], length)
    copies = {k: {"size": size[k], "fragment_required": longest[k] / size[k] <= 0.9} for k in size}
    presence = Counter(g for (_, g), c in copies.items() if c["size"] >= min_bin_bp)
    return copies, presence


def presence_band(n: int) -> str:
    return "1" if n <= 1 else "2-3" if n <= 3 else "4+"


def by_class(genomes: set[str], pairs: set, copies: dict, presence: Counter) -> dict:
    """Counts of distinct genomes by fragment class and by sample presence."""
    fragment = {g for (s, g) in pairs if copies[(s, g)]["fragment_required"]}
    out = {
        "fragment-required": len(genomes & fragment),
        "single-capable only": len(genomes - fragment),
    }
    for band in ("1", "2-3", "4+"):
        out[f"in {band} samples"] = sum(presence_band(presence[g]) == band for g in genomes)
    return out


# --- ceiling and loss classes --------------------------------------------------------


def candidate_table(run: Run, pool, split_truth, origin, min_bin_bp: int):
    """NC candidates per (sample, genome) and each copy's best cover, by candidate."""
    keys = sorted(split_truth.genome_size)
    index = {k: i for i, k in enumerate(keys)}
    n_keys = len(keys)
    genome = np.array(
        [index.get(split_truth.contig_genome.get(c, UNKNOWN_GENOME), n_keys) for c in run.ids]
    )
    length = run.lengths.astype(np.float64)
    size_of = np.array([split_truth.genome_size[k] for k in keys], dtype=np.float64)
    cover = np.zeros(n_keys)
    cover_at = np.full(n_keys, -1)
    nc = []
    seen = set()
    for k, (name, members) in enumerate(pool):
        members = np.sort(members)
        tag = members.tobytes()
        if tag in seen:
            continue
        seen.add(tag)
        size = length[members].sum()
        if size < min_bin_bp:
            continue
        bp = np.bincount(genome[members], weights=length[members], minlength=n_keys + 1)[:n_keys]
        frac = bp / size_of
        better = frac > cover
        cover[better] = frac[better]
        cover_at[better] = k
        top = bp.max()
        if top == 0:
            continue
        majority = int(np.flatnonzero(bp == top)[-1])
        if top / size_of[majority] > NC_COMPLETENESS and 1.0 - top / size < NC_CONTAMINATION:
            nc.append((name, origin[keys[majority]], members))
    best = {}
    for i, key in enumerate(keys):
        entry = {"cover": float(cover[i])}
        if cover_at[i] >= 0:
            members = pool[cover_at[i]][1]
            bp = np.bincount(genome[members], weights=length[members], minlength=n_keys + 1)
            size = bp.sum()
            bp[i] = 0
            other = int(np.argmax(bp))
            entry["mixed_with"] = origin[keys[other]][1] if other < n_keys else "unknown"
            entry["mixed_share"] = float(bp[other] / size)
        best[origin[key]] = entry
    return nc, best


def ceilings(nc, n_contigs: int) -> tuple[int, int]:
    """Most distinct genomes, and most pairs, that disjoint whole NC candidates recover."""
    n = len(nc)
    if n == 0:
        return 0, 0
    pairs = sorted({p for _, p, _ in nc})
    genomes = sorted({g for _, g in pairs})
    p_index = {p: i for i, p in enumerate(pairs)}
    g_index = {g: i for i, g in enumerate(genomes)}
    by_pair = sparse.csr_matrix(
        (np.ones(n), ([p_index[p] for _, p, _ in nc], np.arange(n))), shape=(len(pairs), n)
    )
    rows = np.concatenate([m for _, _, m in nc])
    cols = np.repeat(np.arange(n), [len(m) for _, _, m in nc])
    by_contig = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_contigs, n))
    shared = np.asarray((by_contig > 0).sum(axis=1)).ravel() > 1
    disjoint = sparse.vstack([by_pair, by_contig[shared]]).tocsr()

    result = milp(
        c=-np.ones(n),
        constraints=[LinearConstraint(disjoint, -np.inf, 1)],
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
    )
    if not result.success:
        raise RuntimeError(result.message)
    best_pairs = int(round(-result.fun))

    # Distinct genomes: y_g <= sum of x over g's NC candidates in any sample.
    m = len(genomes)
    link = sparse.hstack(
        [
            -sparse.csr_matrix(
                (np.ones(n), ([g_index[p[1]] for _, p, _ in nc], np.arange(n))), shape=(m, n)
            ),
            sparse.identity(m, format="csr"),
        ]
    ).tocsr()
    padded = sparse.hstack([disjoint, sparse.csr_matrix((disjoint.shape[0], m))]).tocsr()
    result = milp(
        c=np.concatenate([np.zeros(n), -np.ones(m)]),
        constraints=[LinearConstraint(padded, -np.inf, 1), LinearConstraint(link, -np.inf, 0)],
        integrality=np.ones(n + m),
        bounds=Bounds(0, 1),
    )
    if not result.success:
        raise RuntimeError(result.message)
    return int(round(-result.fun)), best_pairs


def reachable_pairs(run: Run, split_truth, origin, min_bin_bp: int) -> dict:
    """Reachable (sample, genome) copies and their eligible contigs' median length."""
    eligible = defaultdict(list)
    for c, length in zip(run.ids, run.lengths, strict=True):
        key = split_truth.contig_genome.get(c, UNKNOWN_GENOME)
        if key != UNKNOWN_GENOME:
            eligible[key].append(int(length))
    out = {}
    for key, lengths in eligible.items():
        bp = sum(lengths)
        if bp > NC_COMPLETENESS * split_truth.genome_size[key] and bp >= min_bin_bp:
            out[origin[key]] = float(np.median(lengths))
    return out


def tnf_profiles(ds, run: Run, split_truth, origin, wanted: set) -> dict:
    """bp-weighted z-scored log TNF centre and spread for the wanted (sample, genome) copies."""
    index = {c: i for i, c in enumerate(run.ids)}
    seqs: list[str] = [""] * len(run.ids)
    for name, seq in read_fasta(ds.path("contigs")):
        i = index.get(name)
        if i is not None:
            seqs[i] = seq
    tnf = standardize(np.log(kmer_frequencies(seqs, 4, 1.0)))
    del seqs
    key_of = np.array([split_truth.contig_genome.get(c, UNKNOWN_GENOME) for c in run.ids])
    out = {}
    for key in {k for k, p in origin.items() if p in wanted}:
        m = key_of == key
        w = run.lengths[m].astype(np.float64)
        centre = np.average(tnf[m], axis=0, weights=w)
        spread = float(np.average(np.linalg.norm(tnf[m] - centre, axis=1), weights=w))
        out[origin[key]] = (centre, spread)
    return out


# --- main ------------------------------------------------------------------------------


def site_diagnostics(ds_id: str, chosen: str, registry) -> dict:
    ds = registry[ds_id]
    min_bin_bp = ds.protocol["min_bin_bp"]
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(SEPARATOR)
    copies, presence = genome_classes(truth, min_bin_bp)
    out: dict = {"settings": {}}

    runs = {}
    for name in SETTINGS:
        record = latest(ds_id, f"E051-{name}")
        if record:
            runs[name] = Run(record)
    pairs = {name: set(nc_pairs(run.report)) for name, run in runs.items()}
    if ds_id in SEMIBIN2:
        semibin2 = json.loads((runs_dir() / SEMIBIN2[ds_id] / "metrics.json").read_text())
        pairs["semibin2"] = set(nc_pairs(semibin2))
    for name, ps in pairs.items():
        genomes = {g for _, g in ps}
        out["settings"][name] = {**summary(ps), **by_class(genomes, ps, copies, presence)}

    # 1. Depth route: one sample here against its MAM target.
    sample, mam_id = MAM.get(ds_id, ("S1", "cami2-skin-mam-s1"))
    mam = latest(mam_id, "E051-mam-check")
    if mam:
        mam_report = json.loads((runs_dir() / mam["run_id"] / "metrics.json").read_text())
        mam_nc = {g for (_, g) in nc_pairs(mam_report)}
        out["depth_route"] = {"sample": sample, "mam_target": mam_id, "mam_nc": len(mam_nc)}
        for name in runs:
            here = {g for (s, g) in pairs[name] if s == sample}
            out["depth_route"][name] = {
                "nc": len(here),
                "only_mam": len(mam_nc - here),
                "only_here": len(here - mam_nc),
            }

    # 2. SC against CS by genome.
    if "sc-noseeds" in runs and "cs" in runs:
        sc = {g for _, g in pairs["sc-noseeds"]}
        cs = {g for _, g in pairs["cs"]}
        both = pairs["sc-noseeds"] | pairs["cs"]
        out["sc_vs_cs"] = {
            "both": len(sc & cs),
            "only_sc": by_class(sc - cs, both, copies, presence) | {"n": len(sc - cs)},
            "only_cs": by_class(cs - sc, both, copies, presence) | {"n": len(cs - sc)},
        }

    # Against SemiBin2: the genomes only one recovers.
    if "semibin2" in pairs and chosen in pairs:
        ours = {g for _, g in pairs[chosen]}
        theirs = {g for _, g in pairs["semibin2"]}
        both = pairs[chosen] | pairs["semibin2"]
        out["against_semibin2"] = {
            "both": len(ours & theirs),
            "only_v0": by_class(ours - theirs, both, copies, presence) | {"n": len(ours - theirs)},
            "only_semibin2": by_class(theirs - ours, both, copies, presence)
            | {"n": len(theirs - ours)},
        }

    # 3. Offline selection.
    base = runs.get(chosen) or next(iter(runs.values()))
    counts = marker_counts(base)
    offline = {}
    for name, run in runs.items():
        if run.ids != base.ids:
            raise SystemExit(f"{ds_id}: runs disagree on the eligible contigs")
        binning, _ = select(run, run.pool(), counts, run.params())
        if binning != read_bins(run.dir / "bins.tsv"):
            raise SystemExit(f"{ds_id} {name}: offline selection differs from the run's bins")
        offline[name] = summary(nc_pairs(score(binning, truth, min_bin_bp)))
        print(f"{ds_id} {name}: offline selection reproduces the run ({offline[name]})", flush=True)
    if "sc" in runs and "cs" in runs:
        union = runs["sc"].pool("sc:") + runs["cs"].pool("cs:")
        binning, source = select(runs["sc"], union, counts, runs["sc"].params())
        got = nc_pairs(score(binning, truth, min_bin_bp))
        offline["union sc+cs"] = summary(got) | {
            "from_cs": sum(source[b.split("|")[0]].startswith("cs:") for b in got.values())
        }
    pool = base.pool()
    for variant, vpool, params in (
        ("without groups", [c for c in pool if not c[0].startswith("G.")], base.params()),
        ("N50 tie-break", pool, base.params(tie_break="n50")),
    ):
        binning, _ = select(base, vpool, counts, params)
        got = set(nc_pairs(score(binning, truth, min_bin_bp)))
        mine = pairs[chosen]
        offline[variant] = summary(got) | {
            "lost_pairs": len(mine - got),
            "gained_pairs": len(got - mine),
        }
    out["offline"] = offline

    # 4. Ceiling of the chosen setting's pool.
    nc, best = candidate_table(base, pool, split_truth, origin, min_bin_bp)
    union_pairs = {p for _, p, _ in nc}
    distinct, best_pairs = ceilings(nc, len(base.ids))
    selected = pairs[chosen]
    out["ceiling"] = {
        "union": summary(union_pairs),
        "ceiling_nc": distinct,
        "ceiling_pairs": best_pairs,
        "selected": summary(selected),
        "pairs_in_union_not_selected": len(union_pairs - selected),
    }

    # 5. Loss classes of reachable pairs that no candidate recovers.
    reach = reachable_pairs(base, split_truth, origin, min_bin_bp)
    lost = {p: m for p, m in reach.items() if p not in union_pairs}
    together = {p for p in lost if best[p]["cover"] > NC_COMPLETENESS}
    partners = {(p[0], best[p].get("mixed_with")) for p in together}
    profiles = tnf_profiles(ds, base, split_truth, origin, together | partners)
    members_of = defaultdict(list)
    for i, c in enumerate(base.ids):
        key = split_truth.contig_genome.get(c, UNKNOWN_GENOME)
        if key != UNKNOWN_GENOME:
            members_of[origin[key]].append(i)

    def blocked(pair) -> bool:
        """Do two of the copy's contigs long enough for a group share a marker family?

        E050's groups refuse such joins (a family seen twice means two genomes).
        """
        long = [i for i in members_of[pair] if base.lengths[i] >= base.config.long_groups_min_bp]
        seen: set[int] = set()
        for i in long:
            families = set(counts[i].indices.tolist())
            if families & seen:
                return True
            seen |= families
        return False

    classes = Counter()
    pair_class = {}
    for p, median in lost.items():
        if p in together:
            other = (p[0], best[p].get("mixed_with"))
            twin = False
            if p in profiles and other in profiles:
                distance = float(np.linalg.norm(profiles[p][0] - profiles[other][0]))
                twin = distance < TWIN_FRACTION * profiles[p][1]
            pair_class[p] = "twin" if twin else "contaminated"
        elif median >= LONG_MEDIAN:
            pair_class[p] = "long-contig"
            classes["long-contig, long contigs share a marker family"] += blocked(p)
        elif median < SHORT_MEDIAN:
            pair_class[p] = "short-contig"
        else:
            pair_class[p] = "mid-contig"
        classes[pair_class[p]] += 1
    # Distinct genomes (the headline): a genome no sample's pool recovers, classed
    # by its copy that some candidate covers best.
    recovered = {g for _, g in union_pairs}
    by_genome = {}
    for p in sorted(lost, key=lambda q: -best[q]["cover"]):
        if p[1] not in recovered:
            by_genome.setdefault(p[1], pair_class[p])
    out["loss_classes"] = {
        "reachable_pairs": len(reach),
        "reachable_nc": len({g for _, g in reach}),
        "not_in_pool_pairs": len(lost),
        "not_in_pool_nc": len({g for _, g in lost} - {g for _, g in union_pairs}),
        **dict(classes),
        "not_in_pool_nc_by_class": dict(Counter(by_genome.values())),
    }
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sites", nargs="*", default=list(SITES))
    parser.add_argument("--chosen", default="sc", choices=SETTINGS)
    parser.add_argument("--out", type=Path, default=HERE / "diagnostics.json")
    args = parser.parse_args()
    registry = load_registry()
    path = args.out
    out = json.loads(path.read_text()) if path.exists() else {}
    for ds_id in args.sites:
        out[ds_id] = site_diagnostics(ds_id, args.chosen, registry)
        out[ds_id]["chosen"] = args.chosen
        path.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
        print(json.dumps(out[ds_id], indent=1), flush=True)


if __name__ == "__main__":
    main()
