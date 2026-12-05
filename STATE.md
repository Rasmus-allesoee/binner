# State — 2026-12-05

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

## Where we are

**M3 is open (plan.md, D031).** Three experiments are done.
- E053 (D032): tolerant cannot-links joined the default, and
  cluster-and-split was deleted.
- E054 (D033): perfect taxonomy has a large headroom, so M3 builds a
  reference-assisted taxonomy mode.
- E055 (D034): a real classifier keeps. v0 now has that mode, off by
  default.

**v0** (`configs/default.yaml`, D032, reference-free):
- marker genes (SemiBin2's 107-family panel);
- z-scored TNF plus 4× log depth;
- per-sample split-and-cluster: kNN graph, 96-run Leiden grid, fixed seeds;
- candidates: contigs ≥ 200 kb, and groups of long contigs (strict
  cannot-links, plus a set tolerating 4 duplicated families);
- DAS Tool selection with the size tie-break.
- *Optional taxonomy mode* (`taxonomy_candidates: true`,
  `configs/e055-taxonomy.yaml`): one extra candidate per species and sample
  from a taxa file (`binner run --taxonomy`; the card's `taxonomy` file in
  the harness; `binner taxa --metabuli` writes it). Reference-assisted:
  reported apart, never the headline.

**Results so far:**
- *Dev, multi-split Oral, GI, Skin, reference-free:* 564 NC on all contigs
  (202, 168, 194) against SemiBin2's 451; 631 against 491 at ≥ 2 kb;
  fragment-required 393 against 323. MAM targets: 114 against 87.
- *Skin, reference-assisted (E055):* 232 NC on all contigs (+38), 267 at
  ≥ 2 kb (+47; TaxVAMB reports 247, published), MQ 305 against 258,
  purity 97.1% against 95.8%.
- *Test references (E052, D030's default):* v0 250 NC on all contigs on
  Airways + Urogenital against SemiBin2's 216. TaxVAMB reports 238 on
  Airways at ≥ 2 kb against v0's 163.

**E055** ([note](experiments/E055-taxonomy-classifier/README.md)), on Skin:
- *Classifier:* Metabuli 1.2.0 with GTDB R226 species representatives (the
  owner's choice; 378 GB on a temporary VM disk, never in the bucket).
  - 95.6% of bp get a species, and 97.9% of it is consistent with the
    truth. Genus: 98.9% and 99.9%.
  - Median species score 0.94: GTDB holds most Skin genomes or close
    relatives, so real samples with novel genomes will gain less.
- *Uses* (18 pre-registered combinations, best +38 against an oracle +79):
  - candidates per species and sample win;
  - cannot-links give +25, because wrong labels cut 6.2% of within-genome
    edges;
  - splits are worst, and kNN propagation (+20) loses to Metabuli's own
    labels on 1–2 kb contigs;
  - no twin is gained.
- *Logged run* `20261205T052636Z-07e846` reproduces the offline 232
  exactly. The mode adds 33 s to a 15-minute run, while classification
  takes about 1.5 h per site.

**M3's remaining targets** (plan.md):
- the taxonomy mode on the other dev sites (E056), and the other half of
  the oracle's gain (genus candidates, label × cluster candidates);
- twins via strain-aware depth;
- short contigs via recruitment or a better representation (CompleteBin
  was best at short contigs in the owner's thesis);
- the last 42 long-contig pairs (join order, kNN reach).

## Current best and in flight

- `configs/default.yaml` = `configs/e053.yaml` (digest `60372490793e`).
  - Dev runs: Oral `20261204T132329Z-b9b5db`, GI `20261204T130250Z-6a80b3`,
    Skin `20261204T130828Z-765515`.
  - MAM runs: `20261204T130213Z-4ba9f1`, `20261204T130303Z-3fe28e`,
    `20261204T130830Z-a975c0`.
- Reference-assisted: `configs/e055-taxonomy.yaml` (digest `7be186b74c51`),
  Skin run `20261205T052636Z-07e846`.
- The test sites stay sealed until M3's milestone run. Their bins and pools
  are in the bucket only (`binner/runs/E052/`, `binner/baselines/`).
- Nothing in flight. The VM is stopped, and every E055 job disk is deleted.
- Skin's taxonomy files (classification, report, taxa file) are in the
  bucket (`binner/datasets/cami2-skin/taxonomy/`) and in
  `data/cami2-skin/taxonomy/`. The card names the taxa file. GI and Oral
  have none yet.
- E055's cached Leiden labels for each label model are in the bucket
  (`binner/runs/E055/cache/`).
- Local data, all ignored by Git:
  - contigs and depth of Skin, GI and Oral in `data/` (about 3 GB);
  - `data/cami2-taxonomy/`: CAMI's metadata and taxdump, and the
    genome-taxonomy table, which is truth (about 425 MB);
  - caches in `scratch/E050/`–`E055/` (safe to delete).
- Unresolved: spawned Leiden workers hung on the VM when started from
  experiment scripts (not from the pipeline). Experiment scripts use fork
  workers there, with per-phase timeouts.
- Maintenance: pixi warns that `pixi.toml`'s `system-requirements` table
  is deprecated; fix it with a lockfile check.

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU; the region's SSD quota
  is 812 GB.
- The binner repo's VM jobs have used about $57. E055 cost about $4.20, of
  which $0.70 went to a stopped download and a preempted job.
- D026: credits go to our binner, Spot for every job, external tools only
  when a claim needs them.
- Bucket about 398 GB (about $8/month): the read mirror (254 GB, D025),
  Oral's BAMs (45 GB, kept by the owner's choice), run folders of
  E051–E055, CAMI's taxonomy files (93 MB), Skin's taxonomy files (9 MB).
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.

## Next step

E056: the taxonomy mode on all three dev sites. It is the untuned check of
E055 (pre-registered in E055's rule). After it comes strain-aware depth for
twins, the owner's next upgrade after taxonomy.

> Start M3's next experiment in the binner repo: E056, v0's reference-assisted
> taxonomy mode on all three multi-split dev sites. First read STATE.md,
> AGENTS.md, docs/lessons.md (E054–E055 sections), docs/plan.md (M3),
> docs/decisions.md (D033–D034), the E055 note and its scripts
> (vm-e055.sh, vm-e055-run.sh, labels.py, quality.py), and
> src/binner/taxonomy.py.
> 1. Write experiments/E056 with the question and a keep/change/drop rule
> before any run. The mode (configs/e055-taxonomy.yaml, unchanged) must gain
> on Gastrointestinal and Oral, whose labels were never inspected. Give the
> cost estimate first: one Spot job classifying both sites with one database
> fetch, about 3.2 h and $3.60.
> 2. One Spot VM job: fetch the GTDB R226 database once (same archive, same
> temporary pd-ssd disk; never in the bucket), classify GI's and Oral's
> eligible contigs, write their taxa files (`binner taxa --metabuli`),
> upload the classifications and taxa files to each site's taxonomy folder,
> then run `binbench run` with configs/e055-taxonomy.yaml on GI and Oral
> (label E056-taxa). Add the taxa files to the cards.
> 3. On the Mac: label quality per site (quality.py), and E055's offline
> ideas for the other half of the oracle's gain on the logged pools: genus
> candidates beside species ones, and species × Leiden-cluster candidates.
> Report them as exploratory, not as the decision.
> 4. Verdict, docs, STATE; commit, push; recommend the next prompt
> (strain-aware depth for twins, M3 target 3).
