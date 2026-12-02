# State — 2026-12-02

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

**Milestone 1 is done** (D026, D027). M2, our own binner, starts now.
- E044–E046: marker selection recovers 252 of a 253-genome union (D022); the
  harness passes on Oral (SemiBin2 172, VAMB 181 against 178 and 198).
- E047 ([benchmarks.md](docs/benchmarks.md)): SemiBin2 leads on all contigs:
  multi-split Oral 156, GI 153, Skin 142; MAM targets 52, 21, 14 (ceilings 87,
  67, 90; floor 12, 1, 0); marker-guided reclustering adds 42–129%.
- **E048** ([note](experiments/E048-close-m1-comebin/README.md)): COMEBin
  deferred. The GPU set-up works (driver on the boot disk), but the Spot T4
  was preempted 30 s into COMEBin and no on-demand T4 was free for 3 hours.
  COMEBin's published 206 stands, labelled as published.

## Current best and in flight

No binner of ours yet; only the floor. Nothing in flight. The VM is stopped
(its T4 stays attached, at no cost, until the next CPU job removes it).

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU. The binner repo's VM jobs
  used about $39 (E048 under $0.50). D026: credits go to our binner; Spot for
  every job; external tools only when a claim needs them.
- Bucket 397 GB (about $8/month): the read mirror (254 GB, D025) and Oral's
  BAMs (45 GB), kept while COMEBin may still run (D027).
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket, the
  boot disk and Oral's BAMs.

## Next step

E049: M2's v0 binner on the MAM targets, on the Mac. Selection takes nearly
every NC bin a pool offers (E045), so the candidate pool decides.

> Start E049 in the binner repo: M2's v0 binner (docs/plan.md, M2). First read
> STATE.md, AGENTS.md, docs/lessons.md, plan.md, architecture.md, the E044,
> E045 and E047 notes, and src/binner. Branch exp/E049-v0-pipeline; Mac only;
> the three MAM targets; under 5 GB free on the Mac, so keep caches small.
> 1. Write experiments/E049 with the question, plan and decision rule before
> any run. Suggested rule: keep and make it configs/default.yaml if it beats
> the floor on every target and reaches at least 52 of SemiBin2's 87 NC (all
> contigs, three targets summed); otherwise modify.
> 2. Marker stage: gene calls (pyrodigal) and SemiBin2's 107-family HMM
> (pyhmmer; the HMM from the semibin2 environment, sha256 recorded as a
> declared reference), cached per dataset as a file contract. Tests first.
> 3. Candidate pool: intact long contigs as singleton candidates, plus several
> clusterings of z-scored TNF and log depth (for example Leiden on kNN graphs
> over a grid of k and resolutions, as COMEBin and CompleteBin do).
> 4. Selection: E045's DAS Tool selector moved into src/binner, scored with
> the marker stage. No truth in src/binner.
> 5. Score with `binbench run` (NC on all contigs and ≥ 2 kb, MQ, purity,
> assigned fraction, runtime) against SemiBin2 and the floor. In the
> experiment folder only, measure the pool's truth ceiling (E045's ceiling.py)
> against what selection recovers, split into single-contig and fragmented
> genomes. That gap decides E050: selection, or more candidates
> (marker-guided splitting next).
> 6. Verdict, docs, STATE; commit, push; recommend the next step's prompt.
