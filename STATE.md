# State — 2026-11-29

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

Milestone 1 steps 1–5 are done; step 6 (baselines) is next.
- E044/E045: complementary tools; marker selection recovers 252 of 253 (D022).
- Step 3 (D023, [benchmarks.md](docs/benchmarks.md)): multi-split with
  per-sample truth and distinct-genome NC, every run scored on all contigs and
  on ≥ 2 kb, a MAM dev loop, tiered baselines.
- Step 4: `scripts/gcp.sh run` ([cloud.md](docs/cloud.md)) runs unattended jobs.
- **Step 5 (done):** `binbench prepare` made all eight CAMI II datasets, with
  cards, MD5-checked inputs and archives in `binner/datasets/<id>/`:
  - dev multi-split `cami2-oral` (with BAMs), `cami2-gastrointestinal`,
    `cami2-skin`; sealed test `cami2-airways`, `cami2-urogenital`;
  - MAM targets `cami2-oral-mam-s6`, `cami2-gastrointestinal-mam-s0`,
    `cami2-skin-mam-s1`, also on the Mac in `data/` (dev truth files too).
  - Perfect-bin ceilings (runs `step5-oracle`): multi-split Oral 758 NC,
    516 at ≥ 2 kb; MAM targets 87, 67, 90 (Oral sample 6 is the smallest).
  - About 9 VM-hours, about $9. CAMI serves about 8 MB/s per client.

## Current best and in flight

No binner of ours yet. Nothing runs. VM stopped (n2-standard-16); no job disks.

## Cloud

- **Account:** paid, credits until 2027-01-12; quotas 32 vCPUs and 1 GPU.
- **Bucket:** about 143 GB (about $2.85/month), with Oral's 45 GB of BAMs.
- **Owner, before 2027-01-12:** set a budget alert, and decide whether to keep
  the bucket and boot disk.

## Next steps

1. Step 6, starting with harness validation on multi-split Oral (E046):

> Start milestone 1 step 6 in the binner repo (docs/plan.md) with experiment
> E046: harness validation on multi-split Oral. First read STATE.md, AGENTS.md,
> docs/benchmarks.md (ceilings, published numbers, validation rule, baselines),
> docs/cloud.md and datasets/cami2-oral.yaml.
> 1. Give SemiBin2, VAMB, MetaBAT2 and COMEBin each their own pixi environment,
>    run with their documented recommended settings, and add one small runner
>    that turns a dataset folder (contigs, `--aemb` depth, Oral's BAMs) into
>    each tool's inputs and its output into a `contig_id<TAB>bin_id` TSV.
>    Smoke-test each on `cami2-gastrointestinal-mam-s0` on the Mac where it
>    fits, scoring with `binbench eval`.
> 2. Before any VM run, write experiments/E046 with benchmarks.md's rule: at
>    ≥ 2 kb, SemiBin2, COMEBin and VAMB within ±15% of TaxVAMB's 178, 206 and
>    198, and MetaBAT2 the lowest; otherwise investigate the protocol first.
> 3. Run the four tools on `cami2-oral` with `scripts/gcp.sh run`, estimating
>    the cost before each job (SemiBin2 first: it calibrates step 6; use the
>    GPU for COMEBin if CPU would take over about 8 hours). Archive bins to
>    `binner/runs/<run id>/`, score each with `binbench eval`, and report NC,
>    NC ≥2kb, pairs, MQ, purity, assigned fraction and runtime against the
>    ceilings (758 and 516).
> 4. Write the verdict in E046 and INDEX.md. Ask me before deleting Oral's
>    BAMs. Commit and push.
> Then recommend the single strongest next step, why, and its exact prompt.
