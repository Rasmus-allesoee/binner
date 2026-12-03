# State — 2026-12-03

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M2's gate is met on every dev dataset; v0 is ready for M2's milestone run
(D030).**
- *Milestone 1 (done, D026, D027).* SemiBin2 leads tier 1 (E047):
  multi-split Oral 156, GI 153, Skin 142 NC on all contigs; MAM targets 52,
  21 and 14. COMEBin is deferred; its published 206 stands (E048).
- *v0* (E049, D028): marker genes (SemiBin2's 107-family panel), z-scored
  TNF plus 4× log depth, 96 Leiden runs on an exact kNN graph, contigs
  ≥ 200 kb as candidates, DAS Tool selection.
- *E050* (D029): plus groups of long contigs (≥ 100 kb, kNN edges, marker
  cannot-links) and DAS Tool's size tie-break. MAM targets: 113 NC (57, 28,
  28) against SemiBin2's 87; fragment-required 65 against 53.
- **E051** ([note](experiments/E051-multisplit/README.md), D030): v0's
  multi-split mode. `binner run --separator C` (binbench passes the card's
  `split_separator`) and the config key `multisplit`:
  - *split-and-cluster (SC), now the default:* features z-scored over all
    samples; then per sample its own kNN graph, Leiden grid, seeds,
    long-contig groups and DAS Tool selection;
  - *cluster-and-split (CS), an option:* one graph over all samples, every
    cluster split by sample; needs `leiden_fix_seeds: false`.
  - On single-sample inputs both bin exactly as E050 (checked bin for bin).
- **Result (SC): 543 NC on all contigs (Oral 196, GI 161, Skin 186) against
  SemiBin2's 451**; 611 against 491 at ≥ 2 kb; fragment-required 367
  against 323. Purity 96–98% against 81–90%; assigned fraction lower
  (46–79% against 53–86%).
  - CS 539, SC without fixed seeds 544: the architectures tie on distinct
    genomes. CS finds more genome-sample pairs and costs 1.6–4.8× the time.
  - Their pools complement each other: DAS Tool on SC ∪ CS gains 4–5
    genomes per site offline (557 against 543).
  - Concatenation depth barely costs v0 (MAM-target samples: 26 vs 28,
    32 vs 28, 57 vs 57).
  - E050's groups still carry 13–20 NC per site.
  - Selection takes 543 of the pools' 570-genome ceiling (95%). Reachable
    genomes no candidate recovers: 119 short-contig, 113 contaminated, 99
    composition twins, 39 long-contig. 70 of 100 lost long-contig pairs are
    blocked by E050's strict cannot-links (genomes carry a few duplicated
    markers).
  - The 52 genomes only SemiBin2 recovers are all fragment-required.

## Current best and in flight

- `configs/default.yaml` = `configs/e051-sc.yaml` (digest `d45935f0fe6d`).
  E051 runs (commit `daa5b0a`): Oral `20261203T161907Z-62548f`, GI
  `20261203T144742Z-d165f6`, Skin `20261203T151254Z-9bbd47`; MAM targets
  `E051-mam-check` (identical to E050's bins).
- Keys added to a method later (`ADDED_KEYS`) leave older digests unchanged
  at their default (E049's v0 is still `69243ae8fc1a`, E050's
  `44806faecb64`).
- The marker HMM is a declared reference in `data/refs/` (not in Git) and,
  for VM jobs, in the bucket (`binner/refs/`).
- Nothing in flight. The VM is stopped; the job disk is deleted.
- Local data: Skin, GI and Oral contigs (and Skin's depth) in `data/` for
  the diagnostics, about 2.6 GB; `scratch/E050/` and `scratch/E051/` hold
  caches (safe to delete).

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU. The binner repo's VM jobs
  have used about $43 (E051 about $4). D026: credits go to our binner, Spot
  for every job, external tools only when a claim needs them.
- Bucket about 397 GB (about $8/month): the read mirror (254 GB, D025) and
  Oral's BAMs (45 GB, kept by the owner's choice); E051's run folders are in
  `binner/runs/E051/`.
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

M2's first milestone run: v0 and tier 1 on the sealed test sites, once.

> Start M2's first milestone run in the binner repo: v0 (configs/default.yaml,
> D030) and tier 1 (SemiBin2 from split depth, VAMB, MetaBAT2) on the sealed
> multi-split test sites cami2-airways and cami2-urogenital. First read
> STATE.md, AGENTS.md, docs/lessons.md (E047, E049–E051 sections),
> docs/plan.md (M2), docs/benchmarks.md (protocol, datasets and roles),
> docs/cloud.md, the E047 and E051 notes and both test cards.
> 1. Write experiments/E052 with the question, the exact runs, a cost and time
> estimate (E051's scaling: SC Leiden about 5 µs per edge and run per thread;
> Airways has 4.1 million contigs) and what will be reported, before any run.
> The test sets are sealed: score them only with `--milestone "<reason>"` from
> a clean pushed commit, never look at per-genome test results to change
> anything, and record every access.
> 2. One Spot VM job (docs/cloud.md: self-stop, maximum-runtime fallback):
> binbench run with configs/default.yaml on both sites, and binbench baseline
> for SemiBin2 (split depth), VAMB and MetaBAT2 on both sites as in E047, each
> output uploaded as it ends.
> 3. Score the baselines with binbench eval --milestone, report NC on all
> contigs and ≥ 2 kb, NC pairs, fragment-required, MQ, purity, assigned
> fraction, runtime and memory against the dev results.
> 4. Verdict, docs (benchmarks.md test table, plan.md: M2 closed, M3 opened
> with E051's targets), STATE; commit, push; recommend the next prompt.
