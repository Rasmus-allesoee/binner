# State — 2026-11-28

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

Milestone 1 steps 1–4 are done; step 5 (data preparation) is half done.
- E044/E045: complementary tools; marker selection recovers 252 of 253 (D022).
- Step 3 (D023, [benchmarks.md](docs/benchmarks.md)): multi-split with
  per-sample truth and distinct-genome NC, every run scored on all contigs and
  on ≥ 2 kb, a MAM dev loop, tiered baselines.
- Step 4: `scripts/gcp.sh run` ([cloud.md](docs/cloud.md)) runs one command
  unattended and stops the VM on success, failure or its time limit.
- **Step 5:** `binbench prepare` (927d8d0) downloads a CAMI II site with MD5
  checks, maps with strobealign `--aemb`, writes multi-split and MAM datasets
  with `prepare.json`, and uploads them to `binner/datasets/<id>/`.
  - **Ready:** `cami2-oral` (multi-split, 799 genomes, 10 BAMs for COMEBin)
    and `cami2-oral-mam-s6` (89 genomes; on the Mac in `data/`). Perfect bins
    score 87 NC on the MAM target (run 20261128T165132Z-2eedcb).
  - Oral sample 6 is the smallest Oral sample (89 genomes; others 141–320),
    so the Oral MAM loop has a low ceiling.

## Current best and in flight

No binner of ours yet.
- **Running:** job `prep-rest` on n2-standard-16 (Gastrointestinal, Skin,
  Airways, Urogenital; 9-hour cap, about $4–6). Follow it with
  `scripts/gcp.sh jobs` and `scripts/gcp.sh log <job>`; `scripts/gcp.sh wait
  <job>` cleans up its disk.
- When it ends: cards for its six datasets, workload numbers in
  benchmarks.md, then step 6.

## Cloud

- **Account:** paid, with credits until 2027-01-12. Quotas: 32 vCPUs and 1
  GPU. Step 5 so far: about $3 (Oral) plus the running job.
- **Bucket:** about 139 GB (about $2.80/month), including Oral's 45 GB of
  BAMs; delete those after COMEBin runs in step 6.
- **Owner, before 2027-01-12:** set a budget alert, and decide whether to keep
  the bucket and boot disk.

## Next steps

1. Finish step 5 when `prep-rest` ends:

> Finish milestone 1 step 5 in the binner repo. Read STATE.md and AGENTS.md.
> The `prep-rest` job (`scripts/gcp.sh jobs`) prepared Gastrointestinal, Skin,
> Airways and Urogenital. Run `scripts/gcp.sh wait <job>` and check that every
> dataset folder and prepare.json is in `binner/datasets/`. Write the six
> cards like datasets/cami2-oral.yaml (test sites stay `role: test`), add the
> measured numbers to docs/benchmarks.md and docs/plan.md, update STATE.md,
> commit and push. Then recommend the single strongest next step, why, and
> its exact prompt.
