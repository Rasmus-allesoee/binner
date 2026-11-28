# State — 2026-11-28

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

Milestone 1 steps 1–3 are done.
- E044 and E045: dl_binner and SemiBin2 are complementary, and DAS Tool-style
  marker selection recovers 252 of their 253-genome union (D022).
- **Step 3** (D023, amended 2026-11-28; [benchmarks.md](docs/benchmarks.md)):
  - multi-split on per-sample assemblies, NC as distinct genomes, every run
    scored on all contigs and on contigs ≥ 2 kb;
  - MAM dev loop on one sample per dev site;
  - tiered baselines.
- **Harness gap:** multi-split scoring needs per-sample genome sizes. It is
  fixed before step 5; nothing scored so far is affected.

## Current best and in flight

No binner of ours yet. Nothing runs.

## Cloud

- The VM is stopped (30 GB boot disk); the bucket holds about 90 GB.
- **Billing.** The account is paid (upgraded 2026-10-13); billing is enabled.
  Credits run until 2027-01-12, and after that charges reach the card.
- **Quotas:** 32 vCPUs at once and 1 GPU (docs/cloud.md).
- **Workload:** steps 5–6 need about 75–140 hours on 8 vCPUs, or about 1–2
  days on 32 at the same cost.
- **Owner, before 2027-01-12:**
  - set a budget alert;
  - decide whether to keep the bucket and boot disk (about $3/month).

## Next steps: step 4 (cloud runner) and the step 5 harness change

The two are independent and run as separate sessions (cards in the chat).

> Run milestone 1 step 4 in the binner repo (docs/plan.md): the cloud runner.
> First read STATE.md, AGENTS.md, docs/cloud.md, the steps 5–6 workload in
> docs/benchmarks.md, docs/lessons.md (engineering and cloud lessons) and
> scripts/gcp.sh.
> 1. Add `scripts/gcp.sh run`. It starts the VM with a chosen machine type
>    (default e2-highmem-8, at most 32 vCPUs), clones or pulls this repo at a
>    given commit, and masks the apt timers for that boot. It runs one command
>    with a log copied to the bucket, then stops the VM when the command ends
>    or fails. A timer on the VM enforces a hard maximum runtime.
> 2. Add creating and deleting a data disk per job (500 GB pd-standard),
>    with deletion as the default ending.
> 3. Test it on tiny jobs: one success, one failure, and one that hits a short
>    maximum runtime. Show that the VM stopped by itself each time and that
>    the logs reached the bucket.
> 4. Pilot on one Oral sample from CAMI. Time one download stream against
>    several in parallel, and strobealign to SAM against `--aemb` at 8 and 32
>    threads. Update the steps 5–6 estimate in docs/benchmarks.md and
>    recommend the machine for step 5.
> 5. Explain usage in docs/cloud.md in plain language. Stay within the
>    credits: estimate before each paid resource, and ask the owner before
>    anything that could cost real money. Commit and push; never commit
>    credentials, billing account ids or credit balances.
> Then recommend the single strongest next step, why, and its exact prompt.
