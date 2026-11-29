# State — 2026-11-29

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

Milestone 1 steps 1–5 are done; step 6 (baselines) has started with E046.
- E044/E045: complementary tools; marker selection recovers 252 of 253 (D022).
- Step 3 (D023, [benchmarks.md](docs/benchmarks.md)): multi-split with
  per-sample truth and distinct-genome NC, every run scored on all contigs and
  on ≥ 2 kb, a MAM dev loop, tiered baselines.
- Step 5: all eight CAMI II datasets are prepared, carded and archived. Perfect
  bins: multi-split Oral 758 NC, 516 at ≥ 2 kb; MAM targets 87, 67, 90.
- **E046** ([note](experiments/E046-oral-harness-validation/README.md)): harness
  validation on multi-split Oral against TaxVAMB's SemiBin2 178, COMEBin 206,
  VAMB 198 (±15%, ≥ 2 kb) and MetaBAT2 lowest.
  - `binbench baseline` runs SemiBin2, VAMB, MetaBAT2 and COMEBin in their own
    pixi environments and converts their bins; `binbench eval --tool-meta`
    scores them. Smoke tests on the GI MAM target: MetaBAT2 15 NC, VAMB 16.
  - SemiBin2 on 32 CPUs trained at 187 s/epoch (about 47 min per sample), too
    slow for one job, so SemiBin2, VAMB and COMEBin run on a T4
    (`scripts/gcp.sh run --gpu`), as TaxVAMB ran SemiBin2.
  - SemiBin2 needs BAMs or half-contig depth, so it cannot yet run on the MAM
    targets, Gastrointestinal or Skin.

## Current best and in flight

No binner of ours yet. Nothing is running.
- The VM is set to n1-standard-8 + T4 (TERMINATED). us-central1-a had no free
  T4 on 2026-11-29 from 13:20 UTC; starting failed for hours.
- Still to do once a T4 starts: install the NVIDIA driver once (`ssh`, then
  `sudo ubuntu-drivers install --gpgpu` and reboot; check `nvidia-smi`), then
  job A (MetaBAT2 CPU, VAMB `--device cuda`, SemiBin2 `--device cuda`) and job
  B (COMEBin) on n1-standard-16 + T4, each estimated first.

## Cloud

- **Account:** paid, credits until 2027-01-12; quotas 32 vCPUs and 1 GPU.
- **Bucket:** about 143 GB (about $2.85/month), with Oral's 45 GB of BAMs.
- **Owner, before 2027-01-12:** set a budget alert, and decide whether to keep
  the bucket and boot disk.

## Next steps

1. Finish E046:

> Continue E046 in the binner repo (experiments/E046-oral-harness-validation/README.md).
> Read STATE.md, AGENTS.md and docs/cloud.md (GPU jobs). Start the VM with a
> T4 (`scripts/gcp.sh start 2 n1-standard-8 nvidia-tesla-t4`; retry if the zone
> has none), install the NVIDIA driver and check `nvidia-smi`. Then run job A
> (MetaBAT2 on CPU, VAMB and SemiBin2 with `--device cuda`) and job B (COMEBin,
> `--device cuda`) on `cami2-oral` with n1-standard-16 + T4, estimating each
> job's cost first. Score each tool's bins with `binbench eval --tool-meta`,
> apply the note's decision rule, write the verdict, commit and push. Then
> recommend the single strongest next step, why, and its exact prompt.
