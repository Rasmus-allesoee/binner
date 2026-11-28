# State — 2026-11-28

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

Milestone 1 steps 1–2 are done.
- E044 ([note](experiments/E044-oral-standard-metric/README.md)) found that
  dl_binner and SemiBin2 are complementary. On the pooled Oral GSA the
  better one has 222 NC; their union has 253.
- E045 ([note](experiments/E045-marker-selection/README.md)) re-implemented
  DAS Tool's selection with SemiBin2's 107 markers. Over E032, SemiBin2 and
  pre-reclustering bins it recovers 252 NC (92 fragmented; the union has 91).
  Binette's selection reaches 251, and the marker score's AUC is 0.985.
- D022: milestone 2 selects this way, and its effort goes into candidate
  generation, not selection.

## Current best and in flight

No binner of ours yet. Reference numbers: `binbench table --dataset
dlbinner-oral-pooled` (E044, E045). Nothing runs.

## Cloud

Unchanged: the VM is stopped (30 GB boot disk) and the bucket holds about
90 GB. Credits expire 2027-01-12, so milestone 1 steps 4–6 must start now.

## Next step: milestone 1, step 3

Step 4 (the cloud runner) is independent and can run in parallel.

> Run milestone 1 step 3 in the binner repo (docs/plan.md): protocol,
> published numbers and the tool audit. First read STATE.md, AGENTS.md,
> docs/lessons.md, docs/benchmarks.md, docs/plan.md and
> experiments/E045-marker-selection/README.md.
> 1. Protocol. From the VAMB, SemiBin2, COMEBin, TaxVAMB and GenomeFace papers
>    and code (agent_context/tools_repo/ and the papers), settle every *verify*
>    item in docs/benchmarks.md: sites and samples, assemblies, multi-split,
>    minimum contig length, bin floor, depth, evaluator and thresholds. Cite a
>    section or file:line for each.
> 2. Published numbers. Fill the published-numbers table in benchmarks.md
>    (NC per tool and site under each paper's protocol), labelled as published,
>    with exact sources. Flag disagreements between papers.
> 3. Dev-loop protocol. Decide between the owner's MAM (one sample's
>    assembly, every sample's reads mapped to it) and multi-split for fast
>    iteration; keep multi-split for headline comparisons. Estimate data sizes
>    and VM-hours for step 5 (dev: Oral, Gastrointestinal, Skin; test, sealed:
>    Airways, Urogenital), so the cloud work fits before 2027-01-12.
> 4. Tool audit. For CompleteBin, SCGBinner, DCVBin, QuickBin, LorBin, MetaCAT,
>    REMAG and any binner released in 2026 (search the web), record CAMI II
>    results, CPU feasibility and how each builds, splits and refines candidate
>    bins (E045 made candidate generation milestone 2's lever). Recommend at
>    most two extra baselines.
> 5. Record the protocol decision as D023; update benchmarks.md, plan.md and
>    STATE.md. Commit and push.
> Then recommend the single strongest next step, why, and its exact prompt.
