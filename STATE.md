# State — 2026-12-02

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

Milestone 1 steps 1–5 are done; step 6 has tier 1 done, tier 2 left.
- E044/E045: complementary tools; marker selection recovers 252 of 253 (D022).
  Protocol: D023 and [benchmarks.md](docs/benchmarks.md); all eight CAMI II
  datasets prepared, ceilings in benchmarks.md.
- E046 (D024): the harness passes on multi-split Oral (SemiBin2 172, VAMB 181
  against TaxVAMB's 178 and 198 at ≥ 2 kb). COMEBin waits for a free T4.
- **E047 done** ([note](experiments/E047-tier1-dev-suite/README.md), keep).
  SemiBin2 from split-contig depth is within 5% of its BAM run on Oral
  (167 vs 172), slightly low. NC on all contigs / ≥ 2 kb:
  - multi-split: SemiBin2 Oral 156 / 167, GI 153 / 159, Skin 142 / 165; VAMB
    and MetaBAT2 behind (table in benchmarks.md);
  - MAM targets: SemiBin2 52, 21, 14 (ceilings 87, 67, 90).
  - SemiBin2's marker-guided reclustering raises its multi-split NC 42–129%.

## Current best and in flight

No binner of ours yet. **E048** ([note](experiments/E048-close-m1-comebin/README.md),
D026): COMEBin on multi-split Oral at ≥ 2 kb, the last baseline of milestone 1.
No T4 (Spot or on-demand) in us-central1-a on 2026-12-02; a retry loop tries
every 15 minutes until about 19:00 UTC. New: `binbench baseline --min-contig`,
`scripts/gcp.sh run --spot` (about 40% cheaper).

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU (T4 or L4). The binner
  repo's VM jobs used about $39 (E047 about $25). D026: credits now go to our
  binner; external tools only when a claim needs them; Spot for every job.
- Bucket 397 GB (about $8/month): the read mirror of all 49 samples (254 GB,
  D025) and Oral's BAMs until COMEBin has run.
- **Owner, before 2027-01-12:** set a budget alert; decide on bucket and disk.

## Next step

E048: close milestone 1. COMEBin (tier 2) and the tier 1 milestone run on the
test sites both need cloud credits and COMEBin a GPU, which can be out of
stock for hours, so they go first. M2 starts on the Mac after them.

> Start E048 in the binner repo: close milestone 1 (docs/plan.md step 6, D025).
> First read STATE.md, AGENTS.md, docs/benchmarks.md, docs/cloud.md (GPU jobs)
> and the E046 and E047 notes.
> 1. COMEBin needs BAMs. Make sorted BAMs for the three MAM targets from the
> read mirror (`binner/reads/<site>/`, no CAMI download), recorded in the cards
> and archived. Give `binbench baseline`'s COMEBin a min-contig setting so
> multi-split Oral runs at ≥ 2 kb (TaxVAMB's pre-filter) and the MAM targets at
> its 1 kb default. Tests first; `pixi run check` passes.
> 2. Write experiments/E048 with its decision rule (COMEBin within ±15% of
> 206 at ≥ 2 kb on Oral, benchmarks.md) and cost estimates. Install the NVIDIA
> driver once, then run COMEBin with `run --gpu nvidia-tesla-t4`. If no T4 is
> free for a few hours, propose a fallback and its cost before running it.
> 3. Run tier 1 (SemiBin2 from split depth, VAMB, MetaBAT2) on Airways and
> Urogenital as the M1 milestone: clean commit, `--milestone "M1 reference
> numbers"`, two SemiBin2 sites at once. Score, and show `binbench table`.
> 4. Ask the owner before deleting Oral's BAMs. Write the verdict, update
> benchmarks.md, plan.md, INDEX.md and STATE.md, commit and push. Then
> recommend M2's first experiment, why, and its exact prompt.
