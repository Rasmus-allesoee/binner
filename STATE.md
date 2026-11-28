# State — 2026-11-28

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

Milestone 1 steps 1–4 are done.
- E044/E045: complementary tools; marker selection recovers 252 of 253 (D022).
- Step 3 (D023, [benchmarks.md](docs/benchmarks.md)) fixes:
  - multi-split, per-sample truth and distinct-genome NC;
  - every run scored on all contigs and on contigs ≥ 2 kb;
  - a MAM dev loop and tiered baselines.
- **Step 4:** `scripts/gcp.sh run` ([cloud.md](docs/cloud.md)) runs one
  command unattended and stops the VM on success, failure or its time limit.
  All three were tested, and logs land in `gs://…/binner/jobs/`.
- **Pilot:** one Oral sample maps in 1–3 min on n2-standard-32. Downloads
  from CAMI (11–14 MB/s) are the bottleneck, so step 5 takes about 6–8 hours
  (about $10–13).
- Harness gap still open: multi-split scoring needs per-sample genome sizes
  (proposed harness session).

## Current best and in flight

No binner of ours yet. Nothing runs. VM stopped as e2-highmem-8; no job disks.

## Cloud

- **Account:** paid, with credits until 2027-01-12. Quotas: 32 vCPUs and 1
  GPU. This session used about $1–2.
- **Owner, before 2027-01-12:** set a budget alert, and decide whether to keep
  the bucket and boot disk (about $3/month).

## Next steps

1. The harness session (per-sample multi-split truth, both universes), a
   card in the chat.
2. Then step 5:

> Run milestone 1 step 5 in the binner repo (docs/plan.md): data preparation.
> First read STATE.md, AGENTS.md, docs/benchmarks.md (protocol, workload),
> docs/cloud.md, scripts/pilot-mapping.sh and scripts/pilot-multisplit.sh. If
> per-sample multi-split truth is not in binbench yet, add it first (plan step 5).
> 1. Add `binbench prepare` for the CAMI II toy human sites. Download reads as
>    MD5-checked Swift segments and the per-sample assemblies and mappings. Write
>    multi-split datasets (sample-prefixed concatenation, strobealign `--aemb`
>    depth, per-sample truth) and MAM datasets (first sample of Oral,
>    Gastrointestinal and Skin). Make BAMs only for multi-split Oral (COMEBin).
>    Test the parts that run locally.
> 2. Run it with `scripts/gcp.sh run` on n2-standard-32 with a 500 GB
>    pd-balanced disk. Start with the Oral MAM target, then multi-split Oral,
>    Gastrointestinal and Skin, then the sealed test sites (Airways,
>    Urogenital). Try 2–3 downloads at once. Archive prepared inputs (not
>    reads) to `binner/datasets/<id>/`.
> 3. Add one card per dataset (checksums, sizes, protocol), keeping test sites
>    sealed. Fetch the Oral MAM target to the Mac if it fits.
> 4. Estimate cost before each job; ask before anything past the credits.
>    Commit and push.
> Then recommend the single strongest next step, why, and its exact prompt.
