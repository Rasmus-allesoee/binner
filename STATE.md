# State — 2026-12-23

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**E073 is done and merged: two in-batch encoders per sample, pooled as candidates, are the
default (D055).** Real gut cohort **325 NC** in 123 minutes (D054's default 309 in 139;
SemiBin2 265); Oral real 75 NC in 55 minutes (71 in 142) with purity held. Candidly: on the
five cohort samples that did not choose the arm the gain is +2 NC and +0.6% Q, so the upgrade
is mostly speed at no loss. Both VMs are stopped, with no job disks.

**Decided after E073 (D056): recovery upgrades first, the M3 milestone once at the end.** E074
is a contig-level cleaner for the contamination our markers miss: 60 default cohort bins are over 90% complete but
5% or more contaminated (SemiBin2 36), and our 107-marker estimate sees under 5% for 31 of the
39 at 5–10% (`experiments/E074-gene-content-quality/`, diagnosis only, free).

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
- **Credits until 2027-01-12.** Keep about $10 for the M3 milestone, which starts by
  2027-01-06 at the latest (D056); the rest for recovery upgrades, E074 first.

## Next step

E074, a contig-level cleaner (plan.md target 18; D056). The milestone waits until the last
upgrade (target 19).

> Start M3's next experiment in the binner repo: E074, a contig-level cleaner (plan.md target 18;
> D056). By sending this prompt the owner approves up to $6 of Spot VM time (C3D). Downloads of
> public tools, databases and model weights need no further OK (CheckM2's database is in the
> bucket). Read STATE.md, AGENTS.md, docs/lessons.md (E061, E067, E070, E071–E073), D050–D056 in
> docs/decisions.md, E074's note (diagnosis, design direction, research beyond binners) and
> `near74.py`, E070's notes on `ops70.py`, `split70.py`, `ko70.py` and Binette, and
> `src/binner/select.py`, `recruit.py` and `encoder.py`.
>
> 60 of the default's cohort bins are over 90% complete but 5% or more contaminated (SemiBin2
> 36). Our 107-marker estimate sees under 5% for most of them, and recruitment adds only about 1%
> of their bp. On Oral real, perfect contig-level cleaning was worth +31 NC where re-choosing
> whole candidates was worth +6 (E070). Build a cleaner that finds the foreign contigs in a bin;
> better selection by a gene-content quality estimate is the quick first half.
>
> 1. Write E074's question and a keep/change/drop rule before any run. The gain must show on
>    the five held-out cohort samples (D25, D3, D30, D7, D9) with seeds the probe did not use
>    (D055); MQ and Q not lower; Oral real's truth guard (NC by truth and purity, D051); a run-time
>    cap with a small margin.
> 2. Shared ground: genes called and annotated once (pyrodigal, DIAMOND with CheckM2's database
>    and settings, as Binette), CheckM2's models scoring any contig set from those counts. Annotate
>    only contigs of bins and candidates that matter.
> 3. The quick half: CheckM2-scored selection over the saved pool (`candidates.npz` of
>    `20261222T225534Z-be5ab7`, and the Oral real run's): how many contaminated bins have an NC
>    candidate.
> 4. The core, truth first on Oral real, then the cohort: (a) the ceiling, truth-perfect cleaning
>    of the encoder default's bins; (b) scorers for foreign contigs: a heuristic (embedding
>    distance, depth deviation, duplicated single-copy KOs) and a learned one trained on synthetic
>    contamination (contigs of the nearest other bins injected into CheckM2-clean NC bins, as
>    doublet detectors do; gradient boosting first, a small set network only if it wins on held-out
>    bins; iterative retraining); (c) policies: CheckM2-accepted greedy removal against the scorer's
>    threshold alone; (d) Deepurify on the same bins as the published learned baseline, if a timing
>    on a few bins fits the budget. Report each scorer's AUC by truth, real NC after cleaning
>    against the ceiling, and CheckM2 NC on the cohort. Gate, before building: the best cleaner
>    plus selection reaches at least +15 CheckM2 NC on the cohort and keeps at least half its
>    Oral-real gain by truth; otherwise stop and report the next candidate.
> 5. If it passes, put the winner in `src/binner` behind config keys, choose on the three-sample
>    probe, and validate once: the cohort with new seeds (the held-out gain decides), Oral real's
>    guard, run time. Promote if it holds; rebase `configs/taxonomy.yaml` and try its taxonomy
>    partitions there. CheckM2 is GPL-3.0: ask the owner before its code enters `src/binner`;
>    running it as a separate program is fine meanwhile.
> 6. Apply the rule, write the verdict, docs and STATE, commit, merge, push, and recommend the
>    next upgrade, or the M3 milestone if the credits are down to its reserve.
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for every
> number, Spot jobs that stop themselves, and ask before spending beyond the approval.
