"""E044: prepare `dlbinner-oral-pooled` and convert three retained Oral binnings.

Reads only from the frozen dl_binner repository (never writes there) and writes:

    data/dlbinner-oral-pooled/
      truth.tsv            contig_id, genome_id, length   (from the evaluator-only join)
      contigs.fna          symlink to dl_binner's source-blind pooled Oral GSA
      depth.tsv            symlink to dl_binner's E024 measured 10-sample depth
      bins/e032-post.tsv            dl_binner E032 post partition
      bins/e040-taxonomy-post.tsv   dl_binner E040 taxonomy post partition
      bins/semibin2-native.tsv      native SemiBin2 2.6.1 (single_easy_bin, 10 BAMs)
      bins/semibin2-prerecluster.tsv  the same run's bins before its marker-guided
                                      reclustering (emitted FASTA bins, >= 200 kb)
      prepare.json         input and output SHA-256s and counts

Every input is checked against the SHA-256 recorded by dl_binner before use. The
contig ids are dl_binner's source-blind ids (C + 64 hex); the CAMI ids (PC#) and
genomes come from `source-blind-join-v1.tsv.gz`, which is cross-checked against
CAMI's own `gsa_pooled_mapping_fixed.tsv`. Contig lengths come from the FASTA and
are cross-checked against the join's coordinates.

Usage: pixi run python experiments/E044-oral-standard-metric/prepare.py [--dl-binner PATH]
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "data" / "dlbinner-oral-pooled"

E014 = "artifacts/e014-multiview-reconstruction"
E040 = "artifacts/e040-taxonomy-and-native-reference/inspection-20261122"
INPUTS = {
    "fasta": (
        f"{E014}/model-input-v1/oral.fna",
        "ecf1c24c01f3c9498c79703dfe82fff20422b907954f0b11ef4e87ea342ff65d",
    ),
    "join": (
        f"{E014}/source-blind-join-v1.tsv.gz",
        "63810d2bc38c605925db6e3e84540ebc8ff3a2c0f30b47885874478925a0b587",
    ),
    "cami_mapping": (
        f"{E014}/oral/gsa_pooled_mapping_fixed.tsv",
        "b91602592043d268e4d08074ed067604ca796202bcf932adefb3f2591a038130",
    ),
    "depth": (
        "artifacts/e024-inspection/20261028T193107Z/verified/work/combined/depth.tsv",
        "4fa47b725701d73feeba60bce9e17e884e10db994d28978e2f3d3682a2ae8da4",
    ),
    "e032_post": (
        "artifacts/e032-biological-candidate-selection/inspection/verified/work/oral-noGLM/"
        "select/result/post-partition.json",
        "516b90c72b3e6aa1a3e43148b9eaf44e9acea134a72ebe66602362827a191d5a",
    ),
    "e032_post_export": (
        "artifacts/e032-biological-candidate-selection/inspection/verified/work/oral-noGLM/"
        "select/result/export/post/assignments.tsv",
        "dfa7d3fe947516e7fab88ca264a48d25ffbed638d1914a2dc4de7f394459e14a",
    ),
    "e040_taxonomy_post": (
        f"{E040}/oral-taxonomy/restored/work/work/oral-noGLM/select/result/post-partition.json",
        "1a02e843e83d15075581be89f086d25d826f2fc8500d17248c3aeb3e8c2d0446",
    ),
    "semibin2_native": (f"{E040}/semibin-oral/restored/work/native/contig_bins.tsv", None),
}
PRERECLUSTER = f"{E040}/semibin-oral/restored/work/native/output_prerecluster_bins"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 22), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fasta_lengths(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    name = None
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in lengths:
                    raise ValueError(f"duplicate FASTA id {name}")
                lengths[name] = 0
            else:
                lengths[name] += len(line.strip())
    return lengths


def read_join(path: Path) -> tuple[dict[str, str], dict[str, str], dict[str, int]]:
    """opaque id -> genome, opaque id -> CAMI id, opaque id -> mapped span length."""
    genome, cami, span = {}, {}, {}
    with gzip.open(path, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        assert header[:3] == ["opaque_id", "anonymous_id", "genome"], header
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if f[0] in genome:
                raise ValueError(f"opaque id listed twice: {f[0]}")
            genome[f[0]], cami[f[0]] = f[2], f[1]
            span[f[0]] = int(f[6]) - int(f[5]) + 1
    return genome, cami, span


def read_cami_mapping(path: Path) -> dict[str, str]:
    out = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] in out:
                raise ValueError(f"CAMI id listed twice: {f[0]}")
            out[f[0]] = f[1]
    return out


def partition_bins(path: Path, prefix: str) -> dict[str, str]:
    data = json.loads(path.read_text())
    ids, assignment = data["ids"], data["assignment"]
    assert len(ids) == len(assignment)
    return {c: f"{prefix}_{a}" for c, a in zip(ids, assignment, strict=True) if a >= 0}


def write_bins(path: Path, bins: dict[str, str]) -> None:
    with open(path, "w") as out:
        out.write("contig_id\tbin_id\n")
        for contig, label in sorted(bins.items(), key=lambda kv: (kv[1], kv[0])):
            out.write(f"{contig}\t{label}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--dl-binner", default=str(REPO.parent / "dl_binner"))
    args = parser.parse_args()
    root = Path(args.dl_binner).resolve()
    paths = {key: root / rel for key, (rel, _) in INPUTS.items()}

    record: dict = {"inputs": {}, "outputs": {}, "checks": {}}
    for key, (rel, expected) in INPUTS.items():
        digest = sha256(paths[key])
        if expected and digest != expected:
            raise SystemExit(f"{key}: SHA-256 {digest} != recorded {expected}")
        record["inputs"][key] = {"path": f"../dl_binner/{rel}", "sha256": digest}
        print(f"verified {key}")

    lengths = fasta_lengths(paths["fasta"])
    genome, cami, span = read_join(paths["join"])
    assert set(lengths) == set(genome), "FASTA ids and join ids differ"
    bad_span = sum(1 for c in lengths if span[c] != lengths[c])
    record["checks"]["length_equals_join_span"] = len(lengths) - bad_span
    record["checks"]["length_differs_from_join_span"] = bad_span
    cami_genome = read_cami_mapping(paths["cami_mapping"])
    disagree = sum(1 for c in genome if cami_genome.get(cami[c]) != genome[c])
    if disagree:
        raise SystemExit(f"{disagree} contigs disagree with CAMI's gsa_pooled_mapping_fixed.tsv")
    record["checks"]["agrees_with_cami_mapping"] = len(genome)

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "bins").mkdir(exist_ok=True)
    with open(OUT / "truth.tsv", "w") as out:
        out.write("contig_id\tgenome_id\tlength\n")
        for contig in sorted(genome):
            out.write(f"{contig}\t{genome[contig]}\t{lengths[contig]}\n")
    for name, key in (("contigs.fna", "fasta"), ("depth.tsv", "depth")):
        link = OUT / name
        if link.is_symlink() or link.exists():
            link.unlink()
        os.symlink(paths[key], link)

    e032 = partition_bins(paths["e032_post"], "E032")
    # Cross-check the partition against dl_binner's own exported table.
    exported = {}
    with open(paths["e032_post_export"]) as handle:
        next(handle)
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if f[2]:
                exported[f[0]] = f[2]
    assert set(exported) == set(e032), "E032 partition and export assign different contigs"
    same = {}
    for contig, label in exported.items():
        same.setdefault(label, set()).add(e032[contig])
    assert all(len(v) == 1 for v in same.values()), "E032 export groups contigs differently"
    record["checks"]["e032_partition_equals_export"] = len(e032)

    e040 = partition_bins(paths["e040_taxonomy_post"], "E040")
    semibin = {}
    with open(paths["semibin2_native"]) as handle:
        assert next(handle).rstrip("\n").split("\t") == ["contig", "bin"]
        for line in handle:
            contig, label = line.rstrip("\n").split("\t")
            if contig in semibin:
                raise SystemExit(f"SemiBin2 lists {contig} twice")
            semibin[contig] = f"SemiBin_{label}"

    pre: dict[str, str] = {}
    pre_dir = root / PRERECLUSTER
    pre_files = sorted(pre_dir.glob("*.fa.gz"))
    record["inputs"]["semibin2_prerecluster"] = {
        "path": f"../dl_binner/{PRERECLUSTER}",
        "files": len(pre_files),
        "sha256_of_sorted_file_sha256s": hashlib.sha256(
            "".join(sha256(f) for f in pre_files).encode()
        ).hexdigest(),
    }
    for fasta in pre_files:
        label = "pre_" + fasta.name.removesuffix(".fa.gz")
        with gzip.open(fasta, "rt") as handle:
            for line in handle:
                if line.startswith(">"):
                    contig = line[1:].split()[0]
                    if contig in pre:
                        raise SystemExit(f"pre-reclustering bins list {contig} twice")
                    pre[contig] = label

    for name, bins in (
        ("e032-post", e032),
        ("e040-taxonomy-post", e040),
        ("semibin2-native", semibin),
        ("semibin2-prerecluster", pre),
    ):
        unknown = [c for c in bins if c not in genome]
        if unknown:
            raise SystemExit(f"{name}: {len(unknown)} contigs not in the truth")
        write_bins(OUT / "bins" / f"{name}.tsv", bins)
        record["checks"][f"{name}_contigs"] = len(bins)
        record["checks"][f"{name}_bins"] = len(set(bins.values()))

    for path in sorted(OUT.rglob("*.tsv")):
        if not path.is_symlink():
            record["outputs"][str(path.relative_to(OUT))] = sha256(path)
    record["contigs"] = len(genome)
    record["bp"] = sum(lengths.values())
    record["genomes"] = len(set(genome.values()))
    (OUT / "prepare.json").write_text(json.dumps(record, indent=1) + "\n")
    print(json.dumps(record["checks"], indent=1))


if __name__ == "__main__":
    main()
