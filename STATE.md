# State — 2026-12-18

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet it (AGENTS.md).

**Nothing is in flight.** All VMs are stopped, with no job disks. E069 is done: the genus
split is kept as the opt-in reference-assisted mode, `configs/taxonomy.yaml` (D049). The
reference-free default (`configs/default.yaml`, D046) is unchanged.

## Where we are

**M3 is open (plan.md, D031).** Seventeen experiments are done in this repo's M3.
- E053–E063 (D032–D043): tolerant cannot-links, the taxonomy mode, per-assembly EM and `sam`
  depth, S4 selection, recruitment, strain-aware fusion, the learned (numpy) recruiter.
- E064 (D044): CAMI II marine is a dev site. E065 (D045): the virtual co-assembly. E066
  (D046): the calibrated tolerant linker on real MEGAHIT assemblies, which join the decision
  suite as a second tier. E067 (D047): on Oral's real assembly the lost genomes sit in mixed,
  incomplete bins. E068 (D048): the learned linker is dropped; reference-assisted
  mechanisms are allowed.
- **E069 (D049): keep, as an opt-in mode.** After the final join, each bin keeps, per sample,
  its majority genus (Metabuli 1.2.0 + GTDB R226 labels). Other genera leave the bin, or
  become a bin of their own from 200 kb. The split costs about a second.
  - **Kept off:** species labels split strain-rich species (species split 71). D034's species
    candidates fail on real assemblies (72 against 73); `taxonomy_candidates` stays off in
    `src`. DNABERT-S as composition fails its probe (+0.003 kNN share).
  - **Risk:** the split's losses are novel genomes whose contigs scatter over many genera.

**Configs.**
- **`configs/default.yaml` (= `e066.yaml`, D046):** v0 with `dastool_tie_break: misfit`,
  `recruit: learned`, `recruit_fusion: union`, `pooled: joint`, `pooled_tolerance: 8`.
- **`configs/taxonomy.yaml` (D049, digest `8b19dd4b9682`):** the default plus
  `taxonomy_split: genus`. It needs a taxa file (`binner run --taxonomy`; `binbench run` reads
  the card's). A test keeps it equal to the default apart from the split.
- **Taxa files:** the GI, Oral and Skin gold-standard cards, marine's gold standard, and both
  real assemblies.
- **Working depth:** the cards' `files.depth_sam` (D039).

**Results** (NC on all contigs; reference-assisted numbers are reported apart):

| Site | **Default (D046)** | **Taxonomy mode (D049)** | SemiBin2 | Perfect bins |
| --- | ---: | ---: | ---: | ---: |
| Gastrointestinal (gold standard, design) | **190** | 194 | 153 | 265 |
| Oral (gold standard, design) | **253** | 256 | 156 | 758 |
| Marine (gold standard, holdout) | **299** | 301 | 122 | 775 |
| **Gold-standard suite** | **742** | 751 | 431 | 1,798 |
| Oral, real assembly (design) | **73** | 80 | 41 | 405 |
| Marine, real assembly (holdout) | **90** | 89 | not run | — |

- **From scratch with E069's code:**
  - Oral real: run `20261217T175137Z-4ff6a9`; real NC 67, MQ 107, Q 89.3, purity 0.848.
  - Marine real: run `20261218T002058Z-259204`; real NC 78, MQ 109, Q 93.5, purity 0.907.
- **The mode:**
  - Oral real, end to end: run `20261218T022730Z-49be87`; real NC 74, MQ 112, Q 94.8,
    purity 0.855.
  - Marine real: run `20261218T021802Z-18b9f3`; real NC 78, MQ 112, Q 97.6, purity 0.917.
  - Gold standard: GI `20261218T002847Z-f756e6`, Oral `20261218T003234Z-f4d9ac`, marine
    `20261218T055210Z-2616b9`.
- **The default on the gold standard:** E065's runs `20261212T225611Z-73ae0d`,
  `20261212T231000Z-b726e0`, `20261212T232303Z-f2291a`; Skin, outside the suite: 219.
  SemiBin2 on Oral real: `20261216T223434Z-2b970d`.
- **Every logged run now reports** `quality_sum` (Q: per genome, the best bin's completeness
  − 5 × contamination, floored at 0, summed) beside NC, MQ and purity.
- **Test references** (E052): v0 250 NC on Airways + Urogenital against SemiBin2's 216. The
  test sites stay sealed. At M3's milestone, `configs/taxonomy.yaml` runs beside the default
  (D035, D049).

## Tools and data

- **E069 (`experiments/E069-taxonomy-real/`):**
  - `labels69.py`: label quality;
  - `oracle69.py`: truth labels;
  - `split69.py`: the split, offline;
  - `score69.py`: NC, real NC, MQ, Q;
  - `lost69.py`: where a lost genome's bp went;
  - `dnabert69.py`, `probe69.py`: DNABERT-S embeddings and the kNN probe;
  - `vm-e069.sh`: VM steps `run`, `metabuli`, `split`, `embed`.
- **Bucket:** `binner/datasets/<site>/taxonomy/` for every site's labels; E069's runs and bins
  in `binner/runs/E069/`. **Locally:** both real assemblies and their taxa files; scratch bins
  in `scratch/e069/`.
- **Known harness gap:** `binbench baseline --tool semibin2` trains `threads // 6` samples at
  once. Memory allows 4 on 16 vCPUs (about 1.5 hours saved per run).

## Cloud

- **VMs, both TERMINATED, no job disks:** `dl-binner-cpu` (us-central1-a) and `dl-binner-c3d`
  (us-central1-f; C3D, quota 24 vCPUs).
- **Spend:** E069 about $5 (estimated from machine hours). The binner repo's VM jobs total
  about $102.
- **Standing:** two 30 GB boot disks and the bucket (about 490 GB, about $10/month).
- **Credits until 2027-01-12. Owner, before then:** set a budget alert; decide on the bucket
  and the boot disks.

## Next step

E070: a real cohort scored with CheckM2 (plan.md target 14). Every decision so far rests on
CAMI II's simulated reads, and the taxonomy mode's risk shows only on real samples. After
E070, the candidates are:
- completing the cleaned bins (E067: with cleaning, 40 of 51 lost real genomes);
- a label-coherence guard for the split;
- label refinement from depth and composition (Taxometer, TaxDistill). This is the
  deep-learning candidate: perfect species labels reach 86 on Oral real against the split's 80.

> Start M3's next experiment in the binner repo: E070, a real cohort scored with CheckM2
> (plan.md target 14; D049). By sending this prompt the owner approves up to $10 of Spot VM
> time (C3D) and these downloads: one public human-gut short-read cohort from ENA/SRA, the
> CheckM2 database, and GTDB R226 for Metabuli on a temporary job disk. Read STATE.md,
> AGENTS.md, docs/lessons.md (E064, E066, E067, E069), D044–D049 in docs/decisions.md, E066's
> and E069's notes and VM scripts, and docs/benchmarks.md.
>
> CAMI II's reads differ from their genomes at 3.2% of bases, and its genomes are in GTDB or
> close to it. On real samples we know neither how far our lead over SemiBin2 holds nor what
> the genus split costs on novel genomes. Measure both on real reads, without truth.
>
> 1. Choose the cohort. The candidate is Han et al. 2025 (Nat Commun 16:2865)'s Human gut II
>    (PRJNA820119: 200 Illumina NovaSeq runs of 5–12 Gbp; the paper used 30, and published
>    every binner's bins with CheckM2). Check the paper's sample list and data availability.
>    If their assemblies are shared, use them, which makes their bins directly comparable;
>    otherwise follow their protocol (fastp, MEGAHIT per sample, contigs ≥ 1 kb). Write
>    datasets/<id>.yaml (role dev, kind real, no truth) and experiments/E070-... with the
>    question and a rule before any run.
> 2. Subset first: time two samples on the VM, then take the smallest subset that shows
>    multi-sample binning (about 6–10 samples). Make `sam` depth as for the other cards.
> 3. Score without truth: CheckM2 on every bin set, the same version for all. Report NC
>    (> 90/< 5), MQ, Q, bins and bp binned, and run time; add a CheckM2 scorer to `binbench`
>    if needed. Arms: the default, `configs/taxonomy.yaml` (Metabuli + GTDB R226; report label
>    rates and species scores, i.e. novelty), SemiBin2 multi-sample. Add COMEBin only if it
>    fits the budget; otherwise quote Han et al.'s numbers, labelled as published and only if
>    the protocol matches.
> 4. Diagnose the split on real data: bins the split changes, their CheckM2 change, and how
>    novel their labels are (species score, number of genera per bin). Is the novel-genome
>    loss on marine real-sample behaviour?
> 5. Apply the rule, write the verdict, docs and STATE, commit, push, and recommend the next
>    prompt (completing cleaned bins, a label-coherence guard, or label refinement with deep
>    learning).
>
> Follow AGENTS.md's hard rules: sealed test data, truth never in `src/binner`, run ids for
> every number, Spot jobs that stop themselves, and ask before spending beyond the approval.
