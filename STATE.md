# State — 2026-11-29

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

Milestone 1 steps 1–5 are done; step 6 (baselines) is under way.
- E044/E045: complementary tools; marker selection recovers 252 of 253 (D022).
  Protocol: D023 and [benchmarks.md](docs/benchmarks.md). All eight CAMI II
  datasets are prepared; ceilings: multi-split Oral 758 NC (516 at ≥ 2 kb),
  MAM targets 87, 67, 90.
- **E046 done** ([note](experiments/E046-oral-harness-validation/README.md),
  D024). The harness passes on multi-split Oral at ≥ 2 kb:
  - SemiBin2 172 (published 178) and VAMB 181 (published 198);
  - MetaBAT2 121, the lowest, although 68% above its published 72;
  - COMEBin has not run: no T4 was free for over 3 hours.
  - On all contigs SemiBin2 leads (163; VAMB 146) and is purest (84%).
- `binbench baseline` runs each tool in its own pixi environment, `binbench
  eval --tool-meta` scores it. SemiBin2 needs BAMs or `--aemb` depth on its
  split contigs, so it cannot yet run on GI, Skin or the MAM targets.

## Current best and in flight

No binner of ours yet. Nothing runs; the VM is TERMINATED, no job disks.

## Cloud

- Paid account, credits until 2027-01-12; quotas 32 vCPUs, 1 GPU. E046 used
  about $5.4. Bucket about 143 GB ($2.85/month), with Oral's BAMs until COMEBin.
- **Owner, before 2027-01-12:** set a budget alert; decide on bucket and disk.

## Next steps

1. Tier 1 on the dev suite (E047):

> Start E047 in the binner repo: tier 1 baselines on the dev suite (docs/plan.md
> step 6, D024). First read STATE.md, AGENTS.md, docs/benchmarks.md, docs/cloud.md
> and the E046 note.
> 1. Give `binbench prepare` (or a small sibling command) a step that maps every
> sample of a site with strobealign `--aemb` to SemiBin2's split contigs
> (`SemiBin2 split_contigs`, halves `_1`/`_2`), for the multi-split
> concatenation and the site's MAM target, records the files in the card and
> archives them. Teach `binbench baseline`'s SemiBin2 to use them (`-a`) when a
> dataset has no BAMs. Tests first; `pixi run check` passes.
> 2. Write experiments/E047 with its decision rule, then run one download-bound
> job for Oral, Gastrointestinal and Skin on n2-standard-16, estimating the cost
> first. Prepare the test sites' split-contig depth in a second job only (no
> scoring).
> 3. Check the route on multi-split Oral: SemiBin2 from split-contig depth must be
> within about 5% of the BAM run's 172 NC at ≥ 2 kb (D024); if not, stop and
> investigate.
> 4. Run SemiBin2, VAMB, MetaBAT2 and our floor (`configs/baseline-hdbscan.yaml`)
> on multi-split Gastrointestinal and Skin and the three MAM targets, estimating
> each job's cost. Score with `binbench eval --tool-meta`; report NC (both
> universes), pairs, MQ, purity, assigned fraction and runtime against each
> ceiling, and show `binbench table`.
> 5. Write the verdict in E047 and INDEX.md, update STATE.md, commit and push.
> Then recommend the single strongest next step, why, and its exact prompt.
2. Later, tier 2: COMEBin on Oral with `run --gpu` when a T4 is free (cloud.md).
