# State — 2026-12-03

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet that (AGENTS.md).

## Where we are

**M2's binner beats SemiBin2 on the three MAM targets, fragmented genomes
included.** E050 made it the default (D029).
- *Milestone 1 (done, D026, D027).* SemiBin2 leads tier 1 (E047):
  - multi-split Oral 156, GI 153, Skin 142 NC on all contigs;
  - MAM targets 52, 21 and 14.
  - COMEBin is deferred; its published 206 stands (E048).
- *E049 (D028):* v0 = marker genes (SemiBin2's 107-family panel), z-scored
  TNF plus 4× log depth, 96 Leiden runs on an exact kNN graph, contigs
  ≥ 200 kb as candidates, DAS Tool selection. 97 NC on all contigs.
- **E050** ([note](experiments/E050-pool-growth/README.md)): v0 plus
  - groups of long contigs (≥ 100 kb), joined along kNN edges, with shared
    marker families as cannot-links (`binner.groups`);
  - DAS Tool's exact score ties ranked by size before N50.
- **Result: 57, 28 and 28 = 113 NC on all contigs**, against E049's 97 and
  SemiBin2's 87.
  - At ≥ 2 kb: 131 against 120.
  - Purity 93.6–99.4%; assigned fraction 60–87%.
  - No E049 genome is lost.
- **Fragment-required: 65 against SemiBin2's 53**, so M2's gate is met on
  the MAM targets. Most of that gain is genomes of a few long contigs.
- Attribution: the groups recover 10 of 16 long-contig genomes; the size
  tie-break recovers 5 of 6 tie-break genomes.
- Dropped at the design stage:
  - node-size grids (unit, √length): no gain on top of the groups, at twice
    the Leiden time, and unit sizes misled selection;
  - SemiBin2-style marker-guided splitting: its parts were 25–81% pure on
    short contigs.
- Selection takes 113 of the pool's 115-genome ceiling. The pool still
  misses 31 short-contig genomes (Skin), 27 composition twins, 13
  contaminated genomes and 6 long-contig genomes.

## Current best and in flight

- `configs/default.yaml` = `configs/e050.yaml` (digest `44806faecb64`).
  - Run ids: Oral `20261203T030542Z-f1eb05`, GI `20261203T030617Z-1aa9bb`,
    Skin `20261203T031038Z-84c0a8`.
  - All three ran from clean commit `c5f0c3b`.
- Keys added to a method later (`ADDED_KEYS`) leave older digests unchanged
  at their default. E049's v0 is still `69243ae8fc1a`.
- The marker HMM is a declared reference in `data/refs/` (not in Git).
  `pixi run binbench refs` installs it from the semibin2 environment.
- Nothing in flight. The VM is stopped (its T4 stays attached, at no cost,
  until the next CPU job removes it).
- `scratch/E050/` (about 300 MB, local only) caches E050's design inputs:
  features, kNN edges, extra Leiden grids and splits. Safe to delete.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU. The binner repo's VM jobs
  have used about $39. D026: credits go to our binner, with Spot for every
  job and external tools only when a claim needs them.
- Bucket 397 GB (about $8/month): the read mirror (254 GB, D025) and Oral's
  BAMs (45 GB). The owner chose to keep the BAMs (2026-12-02).
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.
- Mac: about 50 GB free.

## Next step

E051 makes v0 run on the multi-split dev sites, then checks it against
SemiBin2 there (D029). As it is, v0 would misread a multi-split bin: one
genome from several samples carries several copies of each marker, which
DAS Tool scores as contamination.

> Start E051 in the binner repo: v0's multi-split mode and the default
> config's first check on the multi-split dev sites (D029). First read
> STATE.md, AGENTS.md, docs/lessons.md (E049 and E050 sections), docs/plan.md
> (M2), docs/architecture.md, docs/cloud.md, the E047 and E050 notes, the
> cards of cami2-oral, cami2-gastrointestinal and cami2-skin, and src/binner.
> Branch exp/E051-multisplit.
> 1. Write experiments/E051 with the question, plan, cost estimate and
> decision rule before any VM run. Suggested rule: v0 is ready for M2's
> milestone run if its summed NC on all contigs over the three sites reaches
> at least 90% of SemiBin2's 451 (156 + 153 + 142) and its fragment-required
> NC is at least SemiBin2's; otherwise the ceiling diagnostics name what
> E052 fixes.
> 2. Multi-split mode in src/binner, tests first, behind a config key whose
> default keeps single-sample behaviour. Cluster the whole concatenation as
> now. Then split every candidate by sample (the contig id prefix, the
> dataset's separator) before marker scoring and DAS Tool selection, so a
> bin never mixes samples. Form long-contig groups within one sample. Check
> on the MAM targets that single-sample bins are unchanged.
> 3. Scaling on the Mac first: run on two or three samples of one site and
> measure time and peak memory per stage (markers, exact kNN, Leiden per
> worker, selection). Extrapolate to the full sites (0.5–3 million contigs;
> E047 counted 100,000–300,000 at ≥ 1.5 kb, so more at ≥ 1 kb), and fix
> what would not fit a 32-vCPU Spot VM (for example Leiden workers against
> memory) before the VM run.
> 4. VM: the three sites in one Spot job (docs/cloud.md: self-stop,
> maximum-runtime fallback), with the cost estimate in the note; ask the
> owner first if it could exceed $5.
> 5. Score with `binbench run` as in E047 (multi-split scoring): NC on all
> contigs and ≥ 2 kb, MQ, purity, assigned fraction, runtime and NC by
> genome class, against SemiBin2, VAMB and MetaBAT2 (E046, E047; the floor
> does not scale to these sites). Run E050's ceiling and attribution
> diagnostics on the sites' pools.
> 6. Verdict, docs, STATE; commit, push; recommend the next step's prompt.
