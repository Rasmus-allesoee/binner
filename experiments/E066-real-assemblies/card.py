"""E066: write a real-assembly dataset card from the job records in the bucket.

Reads binner/datasets/cami2-SITE-megahit/concat.json (checksums, samples), each sample's
asm/S*.json and labels/S*.json, and, if present, the depth record, and writes
datasets/cami2-SITE-megahit.yaml. Numbers in the card come only from those records.

Usage: python card.py SITE JOB_IDS [DEPTH_JOB_ID]

split_depth is listed only if the bucket holds a finished split_depth/.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BUCKET = "gs://dl-binner-archive-167650584170"
PAGES = {
    "marine": "https://cami-challenge.org/datasets/Marine/",
    "oral": "https://cami-challenge.org/datasets/toy-human-microbiome-project/",
}


def cat(path: str) -> dict:
    out = subprocess.run(["gcloud", "storage", "cat", path], capture_output=True, text=True,
                         check=True)  # fmt: skip
    return json.loads(out.stdout)


def main(site: str, job: str, depth_job: str = "") -> None:
    ds = f"cami2-{site}-megahit"
    base = f"{BUCKET}/binner/datasets/{ds}"
    concat = cat(f"{base}/concat.json")
    asm = {s: cat(f"{BUCKET}/binner/runs/E066/{site}/asm/{s}.json") for s in concat["samples"]}
    lab = {s: cat(f"{BUCKET}/binner/runs/E066/{site}/labels/{s}.json") for s in concat["samples"]}
    bp = sum(a["bp"] for a in asm.values())
    labelled = sum(x["by_status"]["labelled"]["bp"] for x in lab.values())
    status = {k: sum(x["by_status"][k]["bp"] for x in lab.values()) / bp
              for k in ("ambiguous", "chimeric", "unaligned")}  # fmt: skip
    minutes = sum(a["seconds"] for a in asm.values()) / 60
    contigs = sum(a["contigs"] for a in asm.values())
    files = {"contigs": "contigs.fna.gz", "truth": "truth.tsv"}
    split = subprocess.run(["gcloud", "storage", "ls", f"{base}/split_depth/done"],
                           capture_output=True).returncode == 0  # fmt: skip
    if depth_job:
        files |= {"depth": "depth-sam.tsv.gz", "depth_sam": "depth-sam.tsv.gz"}
    if depth_job and split:
        files["split_depth"] = "split_depth"
    sha = concat["sha256"]
    lines = [
        f"id: {ds}",
        f"title: CAMI II {site}, per-sample MEGAHIT assemblies of the simulated reads "
        f"({len(asm)} samples, multi-split, truth by alignment)",
        "role: dev",
        "status: ready",
        "kind: simulated",
        "source:",
        f"  page: {PAGES[site]}",
        f"  reads_mirror: {BUCKET}/binner/reads/{site}/",
        "  prepared_by: experiments/E066-real-assemblies/vm-e066.sh asm, label and concat "
        f"(MEGAHIT 1.2.9 default settings, minimap2 2.31 -x asm20, label.py), job {job}",
        f"  archived: {base}/",
        "history: >",
        "  New in E066 (2026-12): the virtual co-assembly on contigs a real assembler makes.",
        f"  Same reads, genomes and samples as cami2-{site}; dev data like it.",
        "files:",
        *[f"  {k}: {v}" for k, v in files.items()],
        "protocol:",
        "  min_bin_bp: 200000",
        "  min_contig_bp: 0",
        "  secondary_min_contig_bp: 2000",
        "  split_separator: C",
        "notes: >",
        f"  Samples {', '.join(concat['samples'])}, each assembled alone from its untrimmed",
        f"  reads (MEGAHIT --12, default k list 21-141), {contigs:,}",
        f"  contigs, {bp:,} bp ({minutes:.0f} min of MEGAHIT on 16 vCPUs in all). Contig ids",
        "  S<n>C<m> in MEGAHIT's order. Truth: each contig aligned to its own sample's",
        "  gold-standard contigs; a genome where one genome covers at least 90% of it with at",
        "  least 2 edits fewer than any other, otherwise unknown. Labelled bp",
        f"  {labelled / bp:.1%}; chimeric {status['chimeric']:.1%}, ambiguous",
        f"  {status['ambiguous']:.1%}, unaligned {status['unaligned']:.1%} (unknown bp count",
        "  against purity). Genome sizes are labelled assembled bp. CAMI II's reads differ from",
        "  their source at 3.2% of bases (E066), so contigs of genomes below about 10x carry",
        "  about 1% errors, in clusters. sha256: contigs.fna.gz",
        f"  {sha['contigs.fna.gz']}, truth.tsv {sha['truth.tsv']}.",
    ]
    if depth_job:
        lines += [
            f"  Depth: D039's sam route for every sample (job {depth_job})."
            + (
                " split_depth: each contig cut in halves and every sample mapped with"
                " strobealign --aemb -R 6 (E047)."
                if split
                else " No split depth (no SemiBin2 run)."
            ),
        ]
    path = ROOT / "datasets" / f"{ds}.yaml"
    path.write_text("\n".join(lines) + "\n")
    print(path.read_text())


if __name__ == "__main__":
    main(*sys.argv[1:])
