# State — 2026-11-28

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

Milestone 1 steps 1–3 are done.
- E044 and E045: dl_binner and SemiBin2 are complementary, and DAS Tool-style
  marker selection recovers 252 of their 253-genome union (D022).
- **Step 3 (D023, [benchmarks.md](docs/benchmarks.md))** settled:
  - *Headline:* multi-split on per-sample gold-standard assemblies of the
    CAMI II toy human sites. Each sample is scored against its own truth, and
    NC counts distinct genomes.
  - *Every run is scored twice:* on all contigs (headline) and on contigs
    ≥ 2 kb.
  - *Dev loop:* MAM on the first sample of Oral, Gastrointestinal and Skin.
  - *Published numbers:* filled in with sources. Harness validation targets
    TaxVAMB's printed Oral values.
  - *Tool audit:* done. Extra baselines: CompleteBin (conditional on a CPU
    pilot) and QuickBin (optional).
- **Harness gap found:** multi-split scoring needs per-sample genome sizes.
  Nothing scored so far is affected; step 5 fixes it.

## Current best and in flight

No binner of ours yet. Nothing runs. A session card for step 4 was proposed
on 2026-11-28 but not started.

## Cloud

Unchanged: the VM is stopped (30 GB boot disk) and the bucket holds about
90 GB. Credits expire 2027-01-12. Steps 5–6 need about 115–215 VM-hours on
one 8-vCPU VM, so step 4 must start now.

## Next step: milestone 1, step 4 (cloud runner)

The step 5 harness change (per-sample truth, distinct-genome NC, both
universes per run) is local and can run in parallel.

> Run milestone 1 step 4 in the binner repo (docs/plan.md): the cloud runner.
> First read STATE.md, AGENTS.md, docs/cloud.md, the step 5 workload in
> docs/benchmarks.md, docs/lessons.md (engineering and cloud lessons) and
> scripts/gcp.sh.
> 1. Add `scripts/gcp.sh run`. It starts the existing VM, clones or pulls this
>    repo at a given commit, and masks the apt timers (unattended-upgrades,
>    needrestart) for that boot. It runs one command with a log that is
>    copied to the bucket, then stops the VM when the command ends or fails.
>    A timer on the VM enforces a hard maximum runtime.
> 2. Add creating and deleting a data disk for a job (500 GB pd-standard for
>    step 5), with deletion as the default ending.
> 3. Test it on tiny jobs: one success, one failure, and one that hits a short
>    maximum runtime. Show that the VM stopped by itself each time and that
>    the logs reached the bucket.
> 4. Time one real piece of step 5 as a pilot: download one Oral sample from
>    CAMI and map it with strobealign. Compare with E024's 31–44 min download
>    and 41–43 min mapping.
> 5. Explain usage in docs/cloud.md in plain language (the owner is new to
>    cloud). Free Trial credits only; ask before anything that could cost real
>    money. Commit and push; never commit credentials or credit balances.
> Then recommend the single strongest next step, why, and its exact prompt.
