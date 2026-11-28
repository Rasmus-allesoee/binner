# State — 2026-11-29

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

Milestone 1 steps 1–3 are done.
- E044 and E045: dl_binner and SemiBin2 are complementary, and DAS Tool-style
  marker selection recovers 252 of their 253-genome union (D022).
- **Step 3 (D023, amended 2026-11-29; [benchmarks.md](docs/benchmarks.md))**:
  - *Headline:* multi-split on per-sample gold-standard assemblies.
  - *Scoring:* each sample against its own truth; NC counts distinct
    genomes; every run scored on all contigs (headline) and on contigs
    ≥ 2 kb.
  - *Dev loop:* MAM on the first sample of Oral, Gastrointestinal and Skin.
  - *Baselines in tiers:* SemiBin2, VAMB and MetaBAT2 everywhere; COMEBin and
    TaxVAMB on Oral only; CompleteBin and QuickBin optional.
- **Harness gap:** multi-split scoring needs per-sample genome sizes. Nothing
  scored so far is affected; it is fixed before step 5.

## Current best and in flight

No binner of ours yet. Nothing runs. Two session cards are proposed: step 4
(cloud runner) and the multi-split harness change. They are independent, so
both can run at once.

## Cloud

- The VM is stopped (30 GB boot disk); the bucket holds about 90 GB.
- Steps 5–6 need about 75–140 VM-hours (3–6 days of unattended VM time),
  well within the credits, which expire 2027-01-12.
- The Free Trial blocks GPUs and quota increases (docs/cloud.md).
- **Owner decision before 2027-01-12:** upgrade to keep the archive bucket,
  or copy what matters elsewhere.

## Next step: milestone 1, step 4 (cloud runner)

> Run milestone 1 step 4 in the binner repo (docs/plan.md): the cloud runner.
> First read STATE.md, AGENTS.md, docs/cloud.md, the steps 5–6 workload in
> docs/benchmarks.md, docs/lessons.md (engineering and cloud lessons) and
> scripts/gcp.sh.
> 1. Add `scripts/gcp.sh run`. It starts the existing VM, clones or pulls this
>    repo at a given commit, and masks the apt timers for that boot. It runs
>    one command with a log copied to the bucket, then stops the VM when the
>    command ends or fails. A timer on the VM enforces a hard maximum runtime.
> 2. Add creating and deleting a data disk per job (500 GB pd-standard),
>    with deletion as the default ending.
> 3. Test it on tiny jobs: one success, one failure, and one that hits a short
>    maximum runtime. Show that the VM stopped by itself each time and that
>    the logs reached the bucket.
> 4. Read the regional CPU quota (`CPUS` for us-central1) and record it in
>    docs/cloud.md, with whether a second VM is possible.
> 5. Pilot: download one Oral sample from CAMI and map it with strobealign,
>    both to SAM and with `--aemb`. Time each against E024 (31–44 min
>    download, 41–43 min mapping) and update the estimate in benchmarks.md.
> 6. Explain usage in docs/cloud.md in plain language. Free Trial credits
>    only; ask before anything that could cost real money. Commit and push;
>    never commit credentials or credit balances.
> Then recommend the single strongest next step, why, and its exact prompt.
