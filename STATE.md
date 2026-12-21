# State — 2026-12-21

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**Nothing is in flight.** Both VMs are stopped, with no job disks. E071 is done and merged:
a learned contrastive encoder as v0's features takes the real gut cohort from 221 to **312
NC** (SemiBin2 265) and holds the real-assembly tier (D053, *keep*). It is not yet the default:
it is still an experiment script, and its training is slow. E072 makes it a fast product stage.

## Where we are

**M3 is open (plan.md, D031).** Nineteen experiments are done in this repo's M3.
- E053–E063 (D032–D043): tolerant cannot-links, the taxonomy mode, `sam` depth, S4
  selection, recruitment, the learned (numpy) recruiter.
- E064–E069 (D044–D049): CAMI II marine; the virtual co-assembly; the tolerant linker; real
  assemblies as a tier; references allowed; the genus split as `configs/taxonomy.yaml`.
- E070 (D050): on a real gut cohort (8 of Han et al.'s Human gut II samples, CheckM2)
  SemiBin2 beat the default 265 to 221; the cause was the representation.
- **E071 (D051–D053): a learned representation.**
  - *Cause:* in a cohort of different people, a genome's depth in the other people's samples
    varies along it; v0's fixed depth weight (tuned on CAMI II, whose samples share strains)
    cut those parts off.
  - *Probe (3 samples):* v0 on SemiBin2's embedding 116 NC against SemiBin2's 111; own-sample
    reweighting 110; our reimplemented encoder from 1 kb **124**.
  - *Full checks:* cohort 312 NC, MQ 510/526 (without/with the pooled pass), Q 398.8/406.7;
    +61 NC on the five samples outside the probe. Oral real 73 = 73 (purity −0.007); marine
    real holdout 88 against 90 (purity +0.002). The pooled pass stays.
  - *Removed:* `depth_own_weight` (lost MQ and Q on eight samples). *Kept in `src`:*
    `features: file` (any embedding inside v0).
  - *Tiers (D051):* the real cohort decides NC; Oral and marine real assemblies guard purity;
    the gold-standard suite runs only at milestones. *D052:* PyTorch may enter `src`.

**Configs.**
- **`configs/default.yaml` (= `e066.yaml`, D046), unchanged:** v0 with `misfit`, `recruit:
  learned`, `recruit_fusion: union`, `pooled: joint`, `pooled_tolerance: 8`.
- **`configs/taxonomy.yaml` (D049):** the default plus `taxonomy_split: genus`.
- **`configs/e071-enc1k-pool.yaml`** (E071's winner): `e063` + `features: file`,
  `min_contig_length: 1000` and the default's pooled keys; needs `enc71.py`'s features.

**Results** (NC; reference-assisted apart):

| Site | Default (D046) | Taxonomy (D049) | SemiBin2 | **Encoder (E071)** |
| --- | ---: | ---: | ---: | ---: |
| Real gut cohort, 8 samples (CheckM2) | 221 | 242 | 265 | **312** |
| Oral, real assembly (design) | 73 | 80 | 41 | 73 |
| Marine, real assembly (holdout) | 90 | 89 | not run | 88 |
| Gold-standard suite | 742 | 751 | 431 | not run (milestone) |

- **E071's runs:** cohort `20261220T131636Z-652f79` (no pass), `20261220T191635Z-ba79a2`
  (pass); Oral `20261220T183417Z-036002`; marine `20261221T023959Z-3f02d1`; probe and encoder
  arms in E071's note. E070's: default `20261218T235849Z-71a4db`, taxonomy
  `20261219T063128Z-2b9be7`, SemiBin2 `20261219T050542Z-4405ef`. Real tier defaults:
  Oral `20261217T175137Z-4ff6a9`, marine `20261218T002058Z-259204`.

**Speed (the owner's concern).** On marine's ten samples (16 vCPUs) the encoder trains for
2.5 h (eight at once, 100 min each on 2 threads: 4 million random negative pairs x 15
epochs per sample), then the binner takes 110 min (its 96-run Leiden grid 58 min). The
default takes 95 min. SemiBin2 on the cohort took 171 min.

## Tools and data

- **E071 (`experiments/E071-learned-representation/`):** `enc71.py` (the encoder; PyTorch in
  the `ml` env; `--variant rep|aug`, `--dump-features`), `emb71.py` (SemiBin2's embedding from
  its saved model), `diag71.py`/`diag71b.py` (depth and kNN diagnosis), `gate71.py` and
  `gate71-targets.json` (the probe gate), `vm-e071.sh` (steps `ds`, `subset`, `checkm2db`,
  `run`, `runf`, `baseline`, `emb`, `enc`, `split66`, `cand`).
- **Bucket:** encoder features `binner/runs/E071/enc2-rep-*.npz` (cohort, Oral, marine);
  runs and bins `binner/runs/E071/runs/`; the cohort under `binner/datasets/prjna820119-megahit/`
  (with split depth); marine real now has split depth.
- **Datasets:** `prjna820119-megahit-s3` (D20, D10, D24; probe subset, new).

## Cloud

- **VMs, both TERMINATED, no job disks:** `dl-binner-cpu` (us-central1-a) and `dl-binner-c3d`
  (us-central1-f; C3D, quota 24 vCPUs). Two 30 GB boot disks remain.
- **Spend:** E071 about $6.6 of its $10. **Standing:** the bucket (about $11/month).
- **Credits until 2027-01-12. Owner:** set a budget alert; decide on the bucket and boot disks.

## Next step

E072: the encoder as a fast product stage, then the new default (plan.md target 16, D053).
Port `enc71.py` into `src/binner`, make split depth in `binner depth`, cut the training time,
validate once and promote. Later: augmentations (`aug` had the best MQ and Q; COMEBin-style
views), contamination our markers miss, completing cleaned bins, label refinement;
GenomeFace's pretrained composition if the encoder stalls (its weights need the owner's OK).

> Start M3's next experiment in the binner repo: E072, the learned encoder as a fast product
> stage and the new default (plan.md target 16; D053). By sending this prompt the owner
> approves up to $8 of Spot VM time (C3D). No new downloads are needed. Read STATE.md,
> AGENTS.md, docs/lessons.md (E059, E070, E071), D051–D053 in docs/decisions.md, E071's note
> and `enc71.py`, `src/binner/depth.py` and `src/binner/pipeline.py`.
>
> E071's encoder takes the real cohort from 221 to 312 NC, but it is an experiment script
> that reads split depth from an experiment tool, and it trains for 2.5 hours on marine's ten
> samples. Make it a product stage that is fast, and promote it if it holds.
>
> 1. Write experiments/E072-... with the question, a speed target and a keep/change/drop rule
>    before any run.
> 2. Port the encoder into `src/binner` (`features: encoder`; PyTorch CPU in the default
>    environment, D052: check the osx-64 solve and install size) and make split depth (each
>    contig's two halves per sample) in `binner depth sample` from the SAM it already reads.
>    Show on the Mac that the product reproduces `enc71.py`'s features for the same inputs
>    and seed.
> 3. Profile, then cut the time: fewer or in-batch negatives, fewer epochs or early stopping,
>    one model trained on all samples instead of one per sample, threads per training, and
>    fewer Leiden runs on the embedding. Choose on the three-sample probe
>    (`prjna820119-megahit-s3`, 124 NC): a faster recipe may lose at most 3 NC there, Q not
>    lower. Target: the encoder no slower than the binner's own stages.
> 4. Validate the chosen recipe once: the cohort (at least 309 NC, Q not lower than 398.8)
>    and the purity guard on Oral and marine real (D051). If it holds, promote it to
>    `configs/default.yaml` with the pooled pass, rebase `configs/taxonomy.yaml` on it, and
>    run the gold-standard suite as the milestone (reported, D051).
> 5. Apply the rule, write the verdict, docs and STATE, commit, merge, push, and recommend
>    the next prompt.
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for
> every number, Spot jobs that stop themselves, and ask before spending beyond the approval.
