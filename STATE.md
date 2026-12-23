# State — 2026-12-23

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**E074 is done: the contig-level cleaner is dropped (D057).** CheckM2-scored selection gives the
cohort +11 NC by CheckM2's own models but costs Oral real 4 NC by truth; no cleaner raises NC
(cohort −5 to +1 by CheckM2, Oral real −15 to 0 by truth). The contamination left in the
encoder's bins is real (truth purity 0.85) but looks like its host: trained on truth labels, a
set network separates it only at AUC 0.79. The default is unchanged (D055, 325 NC). Both VMs are
stopped, with no job disks. E074 cost about $0.2.

## Where we are

**M3 is open (plan.md, D031).** Twenty-two experiments are done in this repo's M3.
- E053–E069 (D032–D049): selection, recruitment, the virtual co-assembly, real assemblies as
  a tier, references allowed, the genus split as `configs/taxonomy.yaml`.
- E070 (D050): on a real gut cohort SemiBin2 beat the old default 265 to 221 (representation).
- E071–E073 (D051–D055): our contrastive encoder, as a product stage, then two in-batch encoders
  per sample pooled as candidates: cohort 325 NC in 123 minutes.
- D056: recovery upgrades first; the M3 milestone once at the end (about $10 reserved; it
  starts by 2027-01-06 at the latest).
- **E074 (D057): a contig-level cleaner, dropped.**
  - *Diagnosis:* 60 default cohort bins are > 90% complete but ≥ 5% contaminated by CheckM2
    (SemiBin2 36); our 107-marker estimate sees under 5% for most of them.
  - *Tool:* `checkm2-counts` (`cm2.py`) scores any contig set with CheckM2 1.1.0's models from
    per-contig counts: 98% NC agreement with CheckM2 on the cohort, 753 bins in 6 seconds.
  - *Truth on Oral real:* CheckM2-judged removal loses true NC (selection −4, cleaning −12, −15);
    even with a perfect contig ordering CheckM2 stops at 73–75 NC where exact removal gives 93.
    The truth ceiling for removing known foreign contigs is +4 (unknown ones too: +18).
  - *Information:* supervised on truth, gradient boosting 0.75 and a set network 0.79 AUC.
    Synthetic contamination from neighbouring clusters is too easy (0.997, through depth).
  - *Real data:* about half of what selection removes from cohort bins is the bin's own
    species (Metabuli labels; on Oral real they track truth).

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

- **E074 (`experiments/E074-gene-content-quality/`; run with `pixi run -e ml`, which holds
  lightgbm and h5py):** `annot74.py` and `vm-e074.sh` (genes and CheckM2's DIAMOND search once per
  dataset), `cm2.py` (`checkm2-counts`), `lib74.py` (a run's contigs, pieces, embedding, depth,
  gene content and truth, aligned; per-contig features relative to a bin), `reach74.py`,
  `clean74.py`, `diag74*.py`, `calls74.py`, `genus74.py` (genus or species labels of removed DNA),
  `export74.py` (pieces to a bins TSV for `binbench eval`). CheckM2 1.1.0's model files come from
  its GitHub release (tag 1.1.0, `checkm2/models` and `checkm2/data`) into `scratch/e074/`.
- **Bucket:** per-contig gene content for the cohort and Oral real (`binner/runs/E074/annot/`);
  E073's runs, bins, pools (`candidates.npz`) and embeddings (`binner/runs/E073/`); E072's encoder
  cache. Halves exist for the cohort, the probe, Oral real and marine real; the gold-standard and
  test cards have none yet.
- **Downloads to the Mac:** use `gcloud storage cat URL > file` for files over about 50 MB;
  `gcloud storage cp` stalls on this connection (sliced downloads).
- **Run log:** `results/runs.jsonl` (103 lines, 0.53 MB) plus closed parts
  `runs-2026-11.jsonl` and `runs-2026-12a.jsonl`; `binbench` reads them all. Close a new part
  before the active file passes 1 MB.

## Cloud

- **VMs, both TERMINATED, no job disks:** `dl-binner-cpu` (us-central1-a) and `dl-binner-c3d`
  (us-central1-f; C3D Spot c3d-highmem-16, about $0.24/h). Two 30 GB boot disks remain.
- **Spend:** E074 about $0.2 of its $6; E073 about $3.3. **Standing:** the bucket (about
  $11/month) and the boot disks ($4.20/month).
- **Credits until 2027-01-12.** Keep about $10 for the M3 milestone, which starts by
  2027-01-06 at the latest (D056); the rest for recovery upgrades, E075 next.

## Next step

E075, new evidence for look-alike contigs (plan.md target 19; D057). The milestone is target 20.

> Start M3's next experiment in the binner repo: E075, new evidence for look-alike contigs
> (plan.md target 19; D057). By sending this prompt the owner approves up to $4 of Spot VM time
> (C3D). Downloads of public tools, databases and model weights need no OK. Read STATE.md,
> AGENTS.md, docs/lessons.md (E067, E070, E071–E074), D051–D057 in docs/decisions.md, E074's
> note and scripts (`lib74.py`, `cm2.py`, `diag74b.py`, `diag74c.py`, `genus74.py`), and
> `src/binner/link.py`.
>
> E074 found the contamination left in the encoder's near-complete bins real but look-alike:
> trained on truth labels, models on our evidence (embedding, depth, GC, gene content) separate
> it only at AUC 0.75–0.79, and CheckM2 cannot judge contig removal. Find a kind of evidence that
> tells look-alike contigs apart, or joins a genome's missing contigs to its bin, before building
> anything.
>
> 1. Write experiments/E075-... with the question and a keep/change/drop rule before any run,
>    after a research audit that looks beyond binners (label propagation and community detection
>    on graphs, assembly-graph refiners such as GraphBin2, MetaCoAG and UnitigBIN, pretrained
>    sequence models).
> 2. Candidate evidence, for Oral real (truth) and the cohort: (a) the assembly graph, each
>    sample's MEGAHIT graph from its final contigs (`megahit_toolkit contig2fastg 141`, as
>    GraphBin does) or exact overlaps of contig ends (link.py's machinery); (b) GenomeFace's
>    pretrained composition embedding (public weights, CPU inference); (c) genus labels as the
>    reference point (taxa files exist).
> 3. Yardsticks, E074's, mostly on the Mac: supervised separability of Oral real's flagged contigs
>    with each evidence added to lib74's features (diag74b/c; from 0.79); for incompleteness, the
>    share of each near-complete genome's missing bp the evidence connects to its bin (truth); on
>    the cohort, the reach by `checkm2-counts` and the species-label check.
> 4. Gate before building: an evidence source that raises separability to at least 0.9, or
>    reaches at least +10 NC by truth on Oral real in cleaning or completion with purity not
>    lower; otherwise stop and report.
> 5. If one passes, build the smallest mechanism that uses it behind a config key (refinement
>    after selection, or an edge term in the kNN graph), validate on the cohort with new seeds
>    (the held-out gain decides) and Oral real's guard, and promote if the rule holds.
> 6. Apply the rule, write the verdict, docs and STATE, commit, merge, push, and recommend the
>    next upgrade or the M3 milestone (about $10 reserved; it starts by 2027-01-06).
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for every
> number, Spot jobs that stop themselves, and ask before spending beyond the approval.
