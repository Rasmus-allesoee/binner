"""E057 step 2: could any depth separate the composition twins? The ceiling from CAMI's truth.

Truth is used here only, on dev sites. Nothing in this file feeds `src/binner`.

Inputs for one multi-split dev site:
- E053's logged run (D032): the eligible contigs (>= 1 kb), their samples and lengths;
- the card's contigs, depth (strobealign --aemb against the concatenation) and truth;
- E054's `twins-<site>.json`: the pairs D032 misses (p = the missed genome copy,
  q = the genome mixed with it in the same sample); twins are its `twin_like` rows;
- CAMISIM's true abundances, `data/cami2-taxonomy/abundance/<site>/abundance<N>.tsv`
  (E057's download), one per sample, in the depth table's column order;
- CAMI's metadata and taxdump (E054's `taxonomy.py`) for every community genome's
  species;
- the site's MAM target (`cami2-<site>-mam-s<N>`: every sample mapped to one sample's
  assembly).

Measured per twin pair, as in E054's `twins.py`: the distance between two copies'
bp-weighted centres in v0's depth space (log1p, z-scored over the eligible contigs),
divided by p's bp-weighted spread there.
- D1, the ceiling: the same ratio with each genome's true coverage, C_k x a_g,k, where
  C_k is the median measured-depth-to-abundance ratio of copies whose species has one
  genome in the site (calibrated per depth column). Also how often the twins' true
  abundance profiles are identical or proportional.
- D2: attraction (is p's measured centre nearer q's true centre than its own?) and
  leaked depth (in samples where p is absent and q present, p's measured depth as a
  share of q's true coverage), with random pairs of different species as the control.
- D3: the share of p's distinct canonical 31-mers (its contigs in that sample) also in
  q (q's contigs in every sample); and the share of p's contig bp in contigs with at
  least 31 k-mers missing from q (about one differing site), the only contigs where
  reads can tell the two strains apart (D3b).
- D4: the ratio with the MAM target's depth (pairs in the target sample) and with the
  concatenated depth's shape (each contig's log profile centred over the samples).

Usage: pixi run python experiments/E057-strain-aware-depth/ceiling.py SITE
Output: ceiling-<site>.json next to this script, and a summary on stdout.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from binbench.datasets import data_root, load_registry
from binbench.truth import UNKNOWN_GENOME, load_truth
from binner.cluster import standardize
from binner.io import read_depth, read_fasta

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MAM = {
    "cami2-oral": "cami2-oral-mam-s6",
    "cami2-gastrointestinal": "cami2-gastrointestinal-mam-s0",
    "cami2-skin": "cami2-skin-mam-s1",
}
METADATA = {
    "cami2-oral": "CAMI_Oral",
    "cami2-gastrointestinal": "CAMI_Gastrointestinal_tract",
    "cami2-skin": "CAMI_Skin",
}
K = 31
SEPARABLE = 2.0
CALIBRATION_MIN_BP = 100_000


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


d51 = _load("e051_diagnostics", ROOT / "experiments" / "E051-multisplit" / "diagnostics.py")
tax = _load("e054_taxonomy", ROOT / "experiments" / "E054-taxonomy-headroom" / "taxonomy.py")


def centre_spread(x: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, float]:
    centre = np.average(x, axis=0, weights=w)
    return centre, float(np.average(np.linalg.norm(x - centre, axis=1), weights=w))


def abundances(site: str, samples: list[str]) -> dict[str, np.ndarray]:
    """Genome -> true abundance per depth column (CAMISIM's abundance<N>.tsv)."""
    root = data_root() / "cami2-taxonomy" / "abundance" / site
    out: dict[str, np.ndarray] = defaultdict(lambda: np.zeros(len(samples)))
    for j, name in enumerate(samples):
        with open(root / f"abundance{name.removeprefix('S')}.tsv") as fh:
            for line in fh:
                genome, value = line.rstrip("\n").split("\t")
                out[genome][j] = float(value)
    return dict(out)


def community_species(site: str) -> dict[str, int]:
    """Species taxid of every genome in the site's CAMI metadata (0 if none)."""
    parent, rank = tax.read_nodes(tax.TAX / "nodes.dmp")
    out = {}
    with open(tax.TAX / f"{METADATA[site]}.metadata.tsv") as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            out[rec["genome_ID"]] = tax.lineage_at(int(rec["NCBI_ID"]), parent, rank).get(
                "species", 0
            )
    return out


_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _i
    _CODE[ord(chr(_b).lower())] = _i


def kmers(seq: str, k: int = K) -> np.ndarray:
    """Distinct canonical k-mers (2 bits per base) of one sequence; windows with N skipped."""
    c = _CODE[np.frombuffer(seq.encode(), dtype=np.uint8)]
    n = len(c) - k + 1
    if n <= 0:
        return np.empty(0, dtype=np.uint64)
    bad = np.convolve((c == 4).astype(np.int32), np.ones(k, dtype=np.int32), "valid") > 0
    c = np.where(c == 4, 0, c).astype(np.uint64)
    fwd = np.zeros(n, dtype=np.uint64)
    rev = np.zeros(n, dtype=np.uint64)
    for j in range(k):
        fwd = (fwd << np.uint64(2)) | c[j : j + n]
        rev = rev | ((np.uint64(3) - c[j : j + n]) << np.uint64(2 * j))
    return np.unique(np.minimum(fwd, rev)[~bad])


def member(values: np.ndarray, sorted_set: np.ndarray) -> np.ndarray:
    """Which of `values` are in `sorted_set` (sorted, unique), by binary search."""
    if not len(sorted_set):
        return np.zeros(len(values), dtype=bool)
    idx = np.minimum(np.searchsorted(sorted_set, values), len(sorted_set) - 1)
    return sorted_set[idx] == values


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("site")
    args = parser.parse_args()
    site = args.site
    registry = load_registry()
    ds = registry[site]
    run = d51.Run(d51.latest(site, "E053"))
    ids, lengths = run.ids, run.lengths.astype(float)
    index = {c: i for i, c in enumerate(ids)}
    truth = load_truth(ds.path("truth"))
    split_truth, origin = truth.by_sample(d51.SEPARATOR)
    depth_table = read_depth(ds.path("depth"))
    samples = list(depth_table.samples)
    depth = depth_table.rows(ids)
    del depth_table
    log_depth = np.log1p(depth)
    mu, sd = log_depth.mean(axis=0), log_depth.std(axis=0)
    x = (log_depth - mu) / sd
    shape = standardize(log_depth - log_depth.mean(axis=1, keepdims=True))
    sd_shape_mu = (log_depth - log_depth.mean(axis=1, keepdims=True)).mean(axis=0)
    sd_shape_sd = (log_depth - log_depth.mean(axis=1, keepdims=True)).std(axis=0)

    key_of = np.array([split_truth.contig_genome.get(c, UNKNOWN_GENOME) for c in ids])
    members: dict[tuple, np.ndarray] = {}
    for key, p in origin.items():
        m = np.flatnonzero(key_of == key)
        if len(m):
            members[p] = m
    species = community_species(site)
    ab = abundances(site, samples)
    assembled = {g for _, g in members}

    # Calibration: copies whose species has one genome among the site's assembled genomes.
    per_species = defaultdict(set)
    for g in assembled:
        per_species[species.get(g, 0)].add(g)
    lone = {g for g in assembled if species.get(g, 0) and len(per_species[species[g]]) == 1}
    mean_depth = {
        p: np.average(depth[m], axis=0, weights=lengths[m]) for p, m in members.items()
    }  # fmt: skip
    calib = [
        (mean_depth[p], ab[p[1]])
        for p, m in members.items()
        if p[1] in lone and p[1] in ab and lengths[m].sum() >= CALIBRATION_MIN_BP
    ]
    c_k = np.array(
        [np.median([md[k] / a[k] for md, a in calib if a[k] > 0]) for k in range(len(samples))]
    )
    errors = [
        np.log2(md[k] / (c_k[k] * a[k]))
        for md, a in calib
        for k in range(len(samples))
        if a[k] > 0 and md[k] > 0
    ]

    def phi(t: np.ndarray) -> np.ndarray:
        return (np.log1p(t) - mu) / sd

    def phi_shape(t: np.ndarray) -> np.ndarray:
        lt = np.log1p(t)
        return (lt - lt.mean() - sd_shape_mu) / sd_shape_sd

    # MAM target depth (D4).
    mam_ds = registry[MAM[site]]
    mam_table = read_depth(mam_ds.path("depth"))
    assert list(mam_table.samples) == samples, "MAM depth columns differ"
    mam_ids = [c for c in ids if c.startswith(mam_ds_target(mam_ds.id) + "C")]
    mam_x = standardize(np.log1p(mam_table.rows(mam_ids)))
    del mam_table
    mam_index = {c: i for i, c in enumerate(mam_ids)}

    with open(ROOT / "experiments" / "E054-taxonomy-headroom" / f"twins-{site}.json") as fh:
        rows = json.load(fh)["pairs"]
    twins = [r for r in rows if r["twin_like"]]

    # D3 needs p's contigs in its sample and q's contigs in every sample.
    wanted_genomes = {r["partner"] for r in twins} | {r["pair"][1] for r in twins}
    seq_of: dict[str, str] = {}
    contig_genome = truth.contig_genome
    for name, seq in read_fasta(ds.path("contigs")):
        if contig_genome.get(name) in wanted_genomes and len(seq) >= 1000:
            seq_of[name] = seq
    kmer_cache: dict[tuple, np.ndarray] = {}

    def kmer_set(contigs: list[str], key: tuple) -> np.ndarray:
        if key not in kmer_cache:
            parts = [kmers(seq_of[c]) for c in contigs if c in seq_of]
            kmer_cache[key] = np.unique(np.concatenate(parts)) if parts else np.empty(0, np.uint64)
        return kmer_cache[key]

    copies_of = defaultdict(list)
    for p, m in members.items():
        copies_of[p[1]].extend(ids[i] for i in m)

    out_pairs = []
    for r in twins:
        p, q = tuple(r["pair"]), (r["pair"][0], r["partner"])
        if p not in members or q not in members:
            continue
        mp, mq = members[p], members[q]
        cp, sp = centre_spread(x[mp], lengths[mp])
        cq, _ = centre_spread(x[mq], lengths[mq])
        ap, aq = ab.get(p[1], np.zeros(len(samples))), ab.get(q[1], np.zeros(len(samples)))
        tp, tq = c_k * ap, c_k * aq
        row = {
            "pair": list(p), "partner": q[1],
            "same_species": species.get(p[1]) == species.get(q[1]),
            "r_meas": float(np.linalg.norm(cp - cq) / sp),
            "r_true": float(np.linalg.norm(phi(tp) - phi(tq)) / sp),
            "abundance_p": ap.tolist(), "abundance_q": aq.tolist(),
            "identical_abundance": bool(np.allclose(ap, aq)),
            "proportional_abundance": bool(
                np.array_equal(ap > 0, aq > 0) and (ap > 0).any()
                and np.allclose((ap / np.where(aq > 0, aq, 1))[aq > 0],
                                (ap / np.where(aq > 0, aq, 1))[aq > 0][0])
            ),
            "attraction": bool(np.linalg.norm(cp - phi(tq)) < np.linalg.norm(cp - phi(tp))),
        }  # fmt: skip
        absent = (ap == 0) & (aq > 0)
        if absent.any():
            row["leak"] = float(np.median(mean_depth[p][absent] / tq[absent]))
        # D4: shape of the concatenated depth.
        cps, sps = centre_spread(shape[mp], lengths[mp])
        cqs, _ = centre_spread(shape[mq], lengths[mq])
        row["r_shape"] = float(np.linalg.norm(cps - cqs) / sps)
        row["r_true_shape"] = float(np.linalg.norm(phi_shape(tp) - phi_shape(tq)) / sps)
        # D4: MAM target depth, for pairs in the target sample.
        if p[0] == mam_ds_target(mam_ds.id):
            ip = [mam_index[ids[i]] for i in mp if ids[i] in mam_index]
            iq = [mam_index[ids[i]] for i in mq if ids[i] in mam_index]
            if ip and iq:
                cpm, spm = centre_spread(mam_x[ip], lengths_of(ip, mam_ids, lengths, index))
                cqm, _ = centre_spread(mam_x[iq], lengths_of(iq, mam_ids, lengths, index))
                row["r_mam"] = float(np.linalg.norm(cpm - cqm) / spm)
        # D3: shared 31-mers.
        kp = kmer_set([ids[i] for i in mp], ("p",) + p)
        kq = kmer_set(copies_of[q[1]], ("q", q[1]))
        if len(kp):
            shared = float(member(kp, kq).mean())
            row["kmer_shared"] = shared
            row["ani_estimate"] = shared ** (1 / K) if shared > 0 else 0.0
            # D3b: which of p's contigs differ from q at all (at least K unshared k-mers,
            # about one differing site): only reads there can tell the strains apart.
            informative_bp = total_bp = 0.0
            for i in mp:
                seq = seq_of.get(ids[i])
                if seq is None:
                    continue
                kc = kmers(seq)
                unshared = int((~member(kc, kq)).sum())
                total_bp += lengths[i]
                informative_bp += lengths[i] * (unshared >= K)
            if total_bp:
                row["informative_bp_share"] = informative_bp / total_bp
        out_pairs.append(row)

    # D2 control: random pairs of different species in one sample.
    rng = np.random.default_rng(0)
    by_sample = defaultdict(list)
    for p in members:
        by_sample[p[0]].append(p)
    control = []
    for _, ps in sorted(by_sample.items()):
        for _ in range(20):
            p, q = (ps[i] for i in rng.choice(len(ps), 2, replace=False))
            if species.get(p[1]) == species.get(q[1]):
                continue
            ap, aq = ab.get(p[1]), ab.get(q[1])
            if ap is None or aq is None:
                continue
            absent = (ap == 0) & (aq > 0)
            entry = {"attraction": None, "leak": None}
            cp, _ = centre_spread(x[members[p]], lengths[members[p]])
            entry["attraction"] = bool(
                np.linalg.norm(cp - phi(c_k * aq)) < np.linalg.norm(cp - phi(c_k * ap))
            )
            if absent.any():
                entry["leak"] = float(np.median(mean_depth[p][absent] / (c_k * aq)[absent]))
            control.append(entry)

    def count(key: str, cut: float = SEPARABLE) -> int:
        return sum(1 for r in out_pairs if r.get(key) is not None and r[key] >= cut)

    def median(values) -> float | None:
        values = [v for v in values if v is not None]
        return round(float(np.median(values)), 3) if values else None

    summary = {
        "twin_pairs": len(out_pairs),
        "calibration": {
            "copies": len(calib),
            "c_k": [round(float(c), 4) for c in c_k],
            "median_abs_log2_error": round(float(np.median(np.abs(errors))), 3),
            "share_within_2x": round(float(np.mean(np.abs(errors) <= 1)), 3),
        },
        "D1": {
            "r_meas_ge_2": count("r_meas"),
            "r_true_ge_2": count("r_true"),
            "r_meas_ge_1": count("r_meas", 1.0),
            "r_true_ge_1": count("r_true", 1.0),
            "r_meas_median": median(r["r_meas"] for r in out_pairs),
            "r_true_median": median(r["r_true"] for r in out_pairs),
            "identical_abundance": sum(r["identical_abundance"] for r in out_pairs),
            "proportional_abundance": sum(r["proportional_abundance"] for r in out_pairs),
            "same_species": sum(r["same_species"] for r in out_pairs),
        },
        "D2": {
            "attraction": sum(r["attraction"] for r in out_pairs),
            "pairs_with_absent_p": sum("leak" in r for r in out_pairs),
            "leak_median": median(r.get("leak") for r in out_pairs),
            "control_pairs": len(control),
            "control_attraction": sum(bool(c["attraction"]) for c in control),
            "control_leak_median": median(c["leak"] for c in control),
        },
        "D3": {
            "pairs": sum("kmer_shared" in r for r in out_pairs),
            "kmer_shared_median": median(r.get("kmer_shared") for r in out_pairs),
            "kmer_shared_quartiles": [
                round(float(q), 3)
                for q in np.quantile(
                    [r["kmer_shared"] for r in out_pairs if "kmer_shared" in r], [0.25, 0.5, 0.75]
                )
            ]
            if any("kmer_shared" in r for r in out_pairs)
            else None,
            "ani_estimate_median": median(r.get("ani_estimate") for r in out_pairs),
            "informative_bp_share_median": median(r.get("informative_bp_share") for r in out_pairs),
            "informative_bp_share_quartiles": [
                round(float(q), 3)
                for q in np.quantile(
                    [r["informative_bp_share"] for r in out_pairs if "informative_bp_share" in r],
                    [0.25, 0.5, 0.75],
                )
            ]
            if any("informative_bp_share" in r for r in out_pairs)
            else None,
        },  # fmt: skip
        "D4": {
            "r_shape_ge_2": count("r_shape"),
            "r_true_shape_ge_2": count("r_true_shape"),
            "mam_pairs": sum("r_mam" in r for r in out_pairs),
            "r_mam_ge_2": count("r_mam"),
            "r_meas_ge_2_same_pairs": sum(
                1 for r in out_pairs if "r_mam" in r and r["r_meas"] >= SEPARABLE
            ),
            "r_true_ge_2_same_pairs": sum(
                1 for r in out_pairs if "r_mam" in r and r["r_true"] >= SEPARABLE
            ),
            "r_mam_median": median(r.get("r_mam") for r in out_pairs),
        },  # fmt: skip
    }
    print(json.dumps(summary, indent=1))
    result = {"site": site, "run": run.record["run_id"], "samples": samples,
              "summary": summary, "pairs": out_pairs}  # fmt: skip
    (HERE / f"ceiling-{site}.json").write_text(json.dumps(result, indent=1) + "\n")


def mam_ds_target(dataset_id: str) -> str:
    """The MAM target's sample name: `cami2-oral-mam-s6` -> `S6`."""
    return "S" + dataset_id.rsplit("-s", 1)[1]


def lengths_of(rows: list[int], mam_ids: list[str], lengths: np.ndarray, index: dict) -> np.ndarray:
    return np.array([lengths[index[mam_ids[i]]] for i in rows])


if __name__ == "__main__":
    main()
