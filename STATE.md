# State — 2026-11-30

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

No binner of ours yet. **Job B** (`20261130t120552z-e047-split-test`,
n2-standard-16, 8-hour cap, about $4) prepares the test sites' split-contig
depth (Airways, Urogenital), no scoring; started 12:05 UTC. Then: check its
records, add `split_depth` and `reads_mirror` to the two test cards, update the
bucket size in cloud.md, commit.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU (T4 or L4). E047 cost about
  $23 (jobs A $6.2, C $13, B about $4).
- Bucket about 298 GB (about $6/month), about 400 GB after job B: the read
  mirror (D025) and Oral's BAMs until COMEBin has run.
- **Owner, before 2027-01-12:** set a budget alert; decide on bucket and disk.

## Next step

E048: close milestone 1. COMEBin (tier 2) and the tier 1 milestone run on the
test sites both need cloud credits and COMEBin a GPU, which can be out of
stock for hours, so they go first. M2 starts on the Mac after them.

> Start E048 in the binner repo: close milestone 1 (docs/plan.md step 6, D025).
> First read STATE.md, AGENTS.md, docs/benchmarks.md, docs/cloud.md (GPU jobs)
> and the E046 and E047 notes. Check that job B's records are in (STATE.md).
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
