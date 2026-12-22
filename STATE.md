# State — 2026-12-22

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**E073 is open on `exp/E073-stronger-encoder`: its research audit is recorded, its design is not
chosen, and nothing has run or been spent.** Both VMs are stopped, with no job disks. E072 is
done and merged:
**the learned encoder is the default** (D054). On the real gut cohort the default now gets
**309 NC** (old default 221, SemiBin2 265); Oral real holds its purity. The speed target was
not reached: training still takes about 100 minutes per run.

## Where we are

**M3 is open (plan.md, D031).** Twenty experiments are done in this repo's M3.
- E053–E069 (D032–D049): selection, recruitment, the virtual co-assembly, real assemblies as
  a tier, references allowed, the genus split as `configs/taxonomy.yaml`.
- E070 (D050): on a real gut cohort SemiBin2 beat the old default 265 to 221 (representation).
- E071 (D051–D053): our contrastive encoder (SemiBin2's training, reimplemented, from 1 kb)
  as v0's features: cohort 312 NC; the tiers (the cohort decides NC, Oral and marine real
  guard purity, the gold suite runs at milestones); PyTorch allowed in `src`.
- **E072 (D054): the encoder as a product stage.**
  - *Product:* `binner.encoder` (`features: encoder`, PyTorch CPU; bit for bit equal to
    `enc71.py`); `binner depth sample --halves` writes each contig's two halves' depth from
    the SAM it already reads (no second mapping); `binner run --split-depth`. Trainings are
    cached by their inputs with per-epoch checkpoints, so a Spot reclaim costs one epoch.
  - *Speed:* every cheaper recipe lost NC on the probe (A0 125; a quarter of the pairs
    112–118; a tenth 92–115; one model for all samples 64–86). Quality follows pairs seen.
  - *Leiden:* resolutions 70–110 gave no NC bin on the embedding; dropping them (arm R) cut
    Leiden time 40% at no loss and joined the default.
  - *Validation:* cohort 309 NC, MQ 534, Q 411.3 (`20261222T001404Z-de4d4c`; full grid 307,
    `20261221T201004Z-6375af`); Oral real 71 NC, real 66, purity 0.8476 against 73, 67,
    0.8478 (`20261222T020917Z-1e4229`; full grid 70, `20261222T043136Z-d81931`).

**Configs.**
- **`configs/default.yaml` (= `e072-promote.yaml`, D054):** v0 on `features: encoder`,
  `min_contig_length: 1000`, Leiden resolutions [1, 5, 10, 30, 50], the pooled pass
  (`joint`, tolerance 8), `recruit: learned`, `misfit`. Needs `--split-depth` (README).
- **`configs/taxonomy.yaml` (D049):** the default plus `taxonomy_split: genus` (a test keeps
  them equal). Not yet measured on the encoder.
- `configs/e066.yaml` is the old default (v0's own features), for comparison.

**Results** (NC; reference-assisted apart):

| Site | Old default (D046) | Taxonomy on old (D049) | SemiBin2 | **Default (D054)** |
| --- | ---: | ---: | ---: | ---: |
| Real gut cohort, 8 samples (CheckM2) | 221 | 242 | 265 | **309** |
| Oral, real assembly (purity guard) | 73 | 80 | 41 | 71 |
| Marine, real assembly (holdout) | 90 | 89 | not run | 88 (E071) |
| Gold-standard suite | 742 | 751 | 431 | not run (milestone) |

- Probe (`prjna820119-megahit-s3`, 3 samples, no pooled pass): A0 125
  (`20261221T112422Z-7c0fe7`); R's grid 124 / 122 with seeds 0 / 1
  (`20261221T233359Z-196243`, `20261221T235538Z-9b27dd`). All arms in E072's note.

**Speed.** Encoder training: 98 minutes on the cohort (8 trainings, 2 threads each, 16 vCPUs)
and 121 on Oral (10 trainings, one thread each: six vCPUs sat idle). v0's own stages after it:
41 minutes on the cohort with the pooled pass (markers cached), 21 on Oral (old default 24). SemiBin2 took 171
minutes on the cohort.

## Tools and data

- **E072 (`experiments/E072-encoder-stage/`):** `vm-e072.sh` (steps `ds:ID`, `halves:SITE`,
  `subhalves:FROM`, `checkm2db`, `run:CONFIG:LABEL`, `runf:CONFIG:LABEL:FROM`; restores and
  syncs the encoder cache), `equiv72.py`, `leiden72.py` (which Leiden runs supply NC bins).
- **Bucket:** encoder cache `binner/runs/E072/cache/` (finished trainings of the probe, the
  cohort and Oral, plus the marker cache); embeddings `binner/runs/E072/emb/`; runs and bins
  `binner/runs/E072/runs/`; halves under `binner/runs/E072/halves/` and in the cohort's and
  Oral real's dataset folders. Gold-standard cards have no halves yet.
- **Housekeeping:** `results/runs.jsonl` is 0.95 MB, near AGENTS.md's 1 MB limit for files in
  Git. Before it passes it, split the log (for example one file per month) and make
  `binbench` read all parts.

## Cloud

- **VMs, both TERMINATED, no job disks:** `dl-binner-cpu` (us-central1-a) and `dl-binner-c3d`
  (us-central1-f; C3D Spot, about $0.24/h). Two 30 GB boot disks remain.
- **Spend:** E072 about $4.4 of its $8. **Standing:** the bucket (about $11/month).
- **Credits until 2027-01-12.** Plan: E073 up to about $8; keep about $10 for the M3
  milestone (the gold suite with halves mapped first, and the sealed test sets).

## Next step

E073: a stronger, faster encoder (plan.md target 17, D054). E072 showed the encoder's
quality follows the pairs it sees, so the upgrade that can raise recovery and cut time at once
is more pairs per unit of compute: in-batch negatives (NT-Xent, as COMEBin), plus views
matched to real within-genome variation (`aug`). Later: contamination our markers miss,
completing cleaned bins, label refinement; GenomeFace's pretrained composition if the encoder
stalls (its weights need the owner's OK).

**Where E073 stands (2026-12-22).** The session was interrupted before the design was chosen, so
the design is left to a new session. The audit is in
`experiments/E073-stronger-encoder/README.md`; its main lead is SCGBinner (MIT, September 2026).
Use the prompt below, from the branch, and read that note first.

> Start M3's next experiment in the binner repo: E073, a stronger, faster encoder (plan.md
> target 17; D054). By sending this prompt the owner approves up to $8 of Spot VM time (C3D).
> No new downloads are needed. Read STATE.md, AGENTS.md, docs/lessons.md (E071, E072),
> D051–D054 in docs/decisions.md, E071's, E072's and E073's notes (E073's holds the audit),
> `enc71.py` (its `aug` variant) and `src/binner/encoder.py`.
>
> The default's encoder (E071's recipe after SemiBin2) gives the real cohort 309 NC, but it
> trains for about 100 minutes, and every cheaper recipe lost NC: quality follows the pairs it
> sees. Find a training that sees more pairs for the same compute, or better pairs, and
> promote it if it recovers more or matches at a fraction of the time.
>
> 1. Write experiments/E073-... with the question and a keep/change/drop rule before any run:
>    a recovery gain must exceed the run-to-run spread (two seeds; E072 saw 2–3 NC), MQ or Q
>    gains without NC loss count, and a speed gain must hold NC within 3 and Q within 1%.
> 2. Arms on the three-sample probe (`prjna820119-megahit-s3`; the default's recipe gives 124
>    and 122 with two Leiden seeds on one embedding; its trainings and markers are cached in the bucket): in-batch
>    negatives (each batch's other contigs, NT-Xent with a temperature; COMEBin and CLMB as
>    references), at A0's compute and at a quarter of it; views matched to real within-genome
>    variation (`aug`; COMEBin's fragments need per-fragment depth, so decide what views the
>    SAM can give); whether A0 still gains from more pairs; all vCPUs used.
> 3. Validate the winner once: the cohort (CheckM2, at least the default's 309 within the
>    rule) and the Oral purity guard (D051). Promote it if it holds; rebase
>    `configs/taxonomy.yaml`.
> 4. Apply the rule, write the verdict, docs and STATE, commit, merge, push, and recommend the
>    next prompt (likely the M3 milestone: the gold-standard suite with halves, the taxonomy
>    mode on the encoder, and the sealed test sets).
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for
> every number, Spot jobs that stop themselves, and ask before spending beyond the approval.
