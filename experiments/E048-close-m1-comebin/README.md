# E048 — Close milestone 1: COMEBin on multi-split Oral, on a lean budget

Status: running (2026-12-02) · Verdict: pending
Branch: none (harness code in `src/binbench`, no `src/binner` change) · Datasets: `cami2-oral` (multi-split, contigs ≥ 2 kb)

## Question

1. Run in our harness at its defaults, does COMEBin land within ±15% of
   TaxVAMB 2026's 206 HQ assemblies on multi-split Oral at ≥ 2 kb? It is the
   last tool in the harness validation rule (benchmarks.md, E046).
2. What else does milestone 1 need, given the credits? On 2026-12-02 the owner
   asked whether running external tools leaves enough for developing our own
   binner, which is the point of the project.

## Plan

Written before any VM run (2026-12-02).

**Spending so far.** The binner repo's VM jobs (steps 4–5, E046, E047) used
about $39 of VM time, plus disks, network and the bucket. Most of the credits
spent earlier went to dl_binner (October–November). Standing charges are now
about $0.30/day (bucket and boot disk).

**Scope (D026).**
- *Run now:* COMEBin on multi-split Oral with contigs ≥ 2 kb only.
- *Not now:*
  - COMEBin on the MAM targets. It needs BAMs from the read mirror (about $1)
    and about $2–3 of GPU time, and no current decision depends on it: M2's
    gate is SemiBin2. Run it only if M2 needs a second reference on its dev
    loop.
  - TaxVAMB. Its taxonomy step needs databases of 100 GB or more and an
    MMseqs2 or Metabuli search over 3.4 Gbp. Its published numbers stand,
    labelled as published.
  - Tier 1 on the test sites. It moves to M2's first milestone, in one job
    with our binner. The cost is the same, the sealed sets are opened once,
    and it no longer competes with development for credits now.
- *Deposited bins, searched first (2026-12-02).* Scoring published bins would
  cost nothing, but none were found for the CAMI II human sites.
  - TaxVAMB 2026's data statement deposits only phyllosphere MAGs and figure
    source data, and its benchmark and figure repositories hold workflows and
    summary tables.
  - `SemiBin2_benchmark` holds commands and a plotting script.
  - COMEBin's Zenodo records hold its code and MEGAHIT assemblies.
  - One 2026 benchmark (PMC13079874) could not be read (browser check).
- *Cheaper machines:* `scripts/gcp.sh run --spot` runs a job as a Spot VM.
  Measured us-central1 prices are about 40% lower: n2-standard-32 $0.93/hour
  instead of $1.55; n1-standard-16 with a T4 $0.62 instead of $1.11. Google
  may stop a Spot VM at any time; `wait` then reports it. A test job ran as
  Spot and finished (`20261202t153659z-spot-check`).

**Run.**
- `binbench baseline --tool comebin --dataset cami2-oral --min-contig 2000
  --device cuda`: COMEBin 1.1.0 `run_comebin.sh` at its defaults on the 10
  sorted BAMs from step 5. The harness gives it the 201,563 contigs of at
  least 2 kb (`--min-contig`, new; COMEBin's own default is longer than 1 kb)
  and records how many it kept.
- TaxVAMB's benchmark ran COMEBin 1.0.4 at its defaults on contigs > 2 kb
  (bwa-mem BAMs). Ours differs in version, mapper (strobealign) and the
  contigs of exactly 2,000 bp.
- *Machine:* n1-standard-16 with one T4, as a Spot VM, and a 150 GB
  pd-balanced data disk. This is the VM's first GPU job, so it first installs
  the NVIDIA driver from Ubuntu's repositories (`ubuntu-drivers install
  --gpgpu`) and checks that PyTorch sees the GPU.

**Cost estimate.**
- COMEBin's paper reports about 6 hours on a GPU for 250,000 contigs; here
  about 3–6 hours with setup, about $2–4 on Spot. The cap is 10 hours (at most
  about $6.5).
- If the Spot VM is preempted, the job runs once more on-demand (at most
  about $11).
- If no T4 is free, for Spot or on-demand, for a few hours, stop and report.
  There is no CPU fallback (an estimated 15–30 hours, E046).

**Decision rule** (benchmarks.md, stated 2026-11-28):
- *Pass:* COMEBin recovers 175–237 NC genomes at ≥ 2 kb (206 ± 15%), and
  MetaBAT2 (121) stays the lowest of the four tools. The harness validation is
  then complete.
- *Miss:* report the number marked as not matching, and check the log first:
  the GPU was used, all 10 BAMs were read, and clustering finished. SemiBin2
  and VAMB already pass, so one tool's miss points to that tool's setup, not
  to the harness (E046).
- *Either way,* then ask the owner whether to delete Oral's BAMs (45 GB,
  about $0.90/month). They can be remade from the read mirror.

## Results

**Launch attempts.**
- 2026-12-02 15:44 UTC, Spot T4 in us-central1-a: stockout. Google listed
  us-central1-b as having Spot T4s, but our VM, its SSH alias and the runner
  are tied to us-central1-a.
- 15:45 UTC, on-demand T4 in us-central1-a: stockout as well, as on
  2026-11-29 (E046).
- 15:47 UTC: the retry loop (`scratch/E048-retry.sh`, not committed; Spot,
  then on-demand, every 15 minutes) got a Spot T4 on its first attempt. Job
  `20261202t154709z-e048-comebin` (commit `5014417`) started at 15:49 UTC.

## Verdict and next

Pending.
