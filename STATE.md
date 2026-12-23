# State — 2026-12-23

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**E073 is done and merged: two in-batch encoders per sample, pooled as candidates, are the
default (D055).** Real gut cohort **325 NC** in 123 minutes (D054's default 309 in 139;
SemiBin2 265); Oral real 75 NC in 55 minutes (71 in 142) with purity held. Candidly: on the
five cohort samples that did not choose the arm the gain is +2 NC and +0.6% Q, so the upgrade
is mostly speed at no loss. Both VMs are stopped, with no job disks.

## Where we are

**M3 is open (plan.md, D031).** Twenty-one experiments are done in this repo's M3.
- E053–E069 (D032–D049): selection, recruitment, the virtual co-assembly, real assemblies as
  a tier, references allowed, the genus split as `configs/taxonomy.yaml`.
- E070 (D050): on a real gut cohort SemiBin2 beat the old default 265 to 221 (representation).
- E071–E072 (D051–D054): our contrastive encoder as v0's features, then as a product stage
  (`binner.encoder`, PyTorch CPU; `binner depth sample --halves`): cohort 309 NC.
- **E073 (D055): a stronger, faster encoder.**
  - *Audit* (in the note): SCGBinner is long-read only; COMEBin's in-batch training and
    ensembles of encoders were the leads.
  - *Probe* (3 samples, no pooled pass; A0 125 NC): one in-batch member 125–128 at a sixth
    to a twelfth of A0's training; the 400-epoch pair in pool 132, and 127 with new seeds;
    pool beat concat in all three pairs; four members in concat 130 twice.
  - *Validation:* cohort pool pair 325 / MQ 532 / Q 413.1 (`20261222T225534Z-be5ab7`);
    one member 321 / 522 / 406.5 (`20261223T012926Z-26ac39`); Oral real pool 75 NC, purity
    0.8447 (`20261223T025721Z-3f1f0c`), one member 70, 0.8431. Held out (D25, D3, D30, D7,
    D9): A0 190 / 323 / 249.7, pool 192 / 324 / 251.2, one member 193 / 315 / 244.6.
  - *Lesson:* validating on the samples that chose the arm inflated the gain (+14 there, +2
    held out). Future recovery rules ask for the gain held out and use new seeds.

**Configs.**
- **`configs/default.yaml` (= `e073-val-pool.yaml`, D055):** v0 on `features: encoder` with
  `encoder_loss: ntxent`, `encoder_members: 2`, `ensemble: pool`, 400 epochs, augmentation;
  Leiden resolutions [1, 5, 10, 30, 50]; the pooled pass; `recruit: learned`. Needs
  `--split-depth` (README).
- **`configs/taxonomy.yaml` (D049):** the default plus `taxonomy_split: genus` (a test keeps
  them equal). Not yet scored on the encoder.
- `configs/e072-promote.yaml` is D054's default (A0); `configs/e066.yaml` the pre-encoder one.

**Results** (NC; reference-assisted apart):

| Site | Old default (D046) | Taxonomy on old (D049) | SemiBin2 | D054 (A0) | **Default (D055)** |
| --- | ---: | ---: | ---: | ---: | ---: |
| Real gut cohort, 8 samples (CheckM2) | 221 | 242 | 265 | 309 | **325** |
| Oral, real assembly (purity guard) | 73 | 80 | 41 | 71 | **75** |
| Marine, real assembly (holdout) | 90 | 89 | not run | 88 (E071) | not run |
| Gold-standard suite | 742 | 751 | 431 | not run | not run (milestone) |

**Speed** (16 vCPUs, markers cached): cohort encoder 65 + binner 58 minutes (A0 98 + 42);
Oral real 30 + 26 (A0 121 + 21). SemiBin2 took 171 minutes on the cohort.

## Tools and data

- **E073 (`experiments/E073-stronger-encoder/`):** `vm-e073.sh` (E072's steps plus `mix`,
  gates `pass:LABEL:MIN:N` and `fail:LABEL:MIN:N`, and `E073_CACHE` to pick the cache
  folder), `union73.py` (NC genomes two runs find together and apart).
- **Bucket:** E072's encoder cache and embeddings (`binner/runs/E072/`); E073's runs, bins and
  caches (`binner/runs/E073/runs/`, `cache/`, `cache-val/`). Halves exist for the cohort, the
  probe, Oral real and marine real; the gold-standard and test cards have none yet.
- **Run log:** `results/runs.jsonl` (99 lines, 0.53 MB) plus closed parts
  `runs-2026-11.jsonl` and `runs-2026-12a.jsonl`; `binbench` reads them all. Close a new part
  before the active file passes 1 MB.

## Cloud

- **VMs, both TERMINATED, no job disks:** `dl-binner-cpu` (us-central1-a) and `dl-binner-c3d`
  (us-central1-f; C3D Spot c3d-highmem-16, about $0.24/h). Two 30 GB boot disks remain.
- **Spend:** E073 about $3.3 of its $8. **Standing:** the bucket (about $11/month).
- **Credits until 2027-01-12.** Keep about $10 for the M3 milestone; the rest for one or two
  more upgrades.

## Next step

The M3 milestone (plan.md target 18; D055), so that the project's headline numbers exist
before the credits end. Later upgrades re-run only what they change.

> Start M3's milestone in the binner repo: E074 (plan.md target 18; D055). By sending this
> prompt the owner approves up to $10 of Spot VM time (C3D). Read STATE.md, AGENTS.md,
> docs/benchmarks.md, docs/lessons.md (E071–E073), D051–D055 in docs/decisions.md, E052's,
> E072's and E073's notes, and the cards in `datasets/`.
>
> The default is now two in-batch encoders per sample (D055): 325 NC on the real gut cohort.
> It has never run on the gold-standard suite or the sealed test sets, whose cards have no
> halves' depth yet. Produce the milestone's numbers, once and cheaply.
>
> 1. Write experiments/E074-... first: what runs, what each number is for, and that no design
>    is chosen from it (test sets: hard rule 1). Check which sites' reads are in the bucket;
>    ask before any download.
> 2. Halves' depth (`binner depth sample --halves`, the SAM route) for the gold-standard
>    cards (GI, Oral, marine) and the test sites (Airways, Urogenital), in one self-stopping
>    Spot job; time two samples first, cache SAM-derived files in the bucket.
> 3. The gold-standard suite on the default, reported against D046's 742 (D051); the taxonomy
>    mode on the encoder on the cohort and Oral real (their taxa files exist).
> 4. The sealed test sets from a clean commit with `--milestone`, the default against E052's
>    references; the taxonomy mode there only if Metabuli fits the budget.
> 5. Write the verdict, the benchmark table in docs/benchmarks.md, STATE, commit, merge, push,
>    and recommend the next upgrade for the remaining credits (candidates: contamination our
>    markers miss, completing cleaned bins, label refinement; GenomeFace's pretrained
>    composition needs the owner's OK).
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for
> every number, Spot jobs that stop themselves, and ask before spending beyond the approval.
