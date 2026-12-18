# E069 — Reference-assisted separation of mixed bins on real assemblies

Status: done (2026-12-18) · Verdict: keep, as the opt-in reference-assisted mode (D049)
Branch: `exp/E069-taxonomy-real` · Datasets: `cami2-oral-megahit` (design; truth only to label
the oracle and to score), then `cami2-marine-megahit` (holdout, once), with
`cami2-gastrointestinal` and `cami2-oral` (gold standard) as the regression check

## Question

On Oral's real assembly the default (D046) keeps 66 of 117 real genomes. E067 found the lost
ones in bins that are both mixed and incomplete, and the genome mixed in is mostly another
species or genus (40 of 49 partners); v0's features and markers do not separate those (markers
flag 3 of 21 mixed bins, because real assemblies lose marker genes). Species and genus labels
do separate them. The owner now allows reference-assisted mechanisms (D048). How much do labels
recover on real assemblies: first with perfect labels (the ceiling), then with a real
classifier (Metabuli with GTDB R226)? And does a pretrained DNA model (DNABERT-S) add to v0's
composition where TNF is weak?

## What the labels can do

v0's taxonomy mode (D034) adds one candidate per species and sample to the pool before
selection; the pooled pass (D045) is newer than the mode and does not use it yet (a config with
both fails today: the pass's inner run has no taxa file). E069 tests three uses:

- **Candidates** (D034), in both passes. In the pooled pass a piece takes the label that holds
  most of its labelled bp. Variants: species, genus, species + genus (E056: genus beside species
  +12 NC over three gold sites).
- **Split** (new): after the final join, each bin (per sample) is divided by label at one rank.
  The label holding most of the bin's labelled bp keeps the bin and its unlabelled contigs;
  every other label with at least 200 kb (the minimum bin) becomes a bin of its own, and
  smaller foreign groups leave the bin. This targets E067's losses directly: markers do not see
  the mixing, labels do. *Clean* is the same without new bins.
- **Both:** candidates, then split.

Split works on finished bins, so it is computed offline on the logged default bins; candidates
change selection and need a product run.

## Measures (written before any run; the owner's request, 2026-12-17)

NC stays the headline. Every arm also reports, from `binbench eval` on the same protocol:
- **MQ** (> 50%, < 10%) and the completeness/contamination grid (50/70/90 × 5/10);
- **bp-weighted purity**;
- **Q, a per-bin quality sum:** for each genome, the best bin's completeness − 5 × contamination
  (as in CheckM's and the pooled join's ranking), floored at 0, summed over distinct genomes;
  so Q is in genome units and has no cliff at 90%;
- **real NC** (gains66: copies holding ≥ 90% of the genome's length) and run time.

A mechanism that raises MQ or Q without losing NC counts as a gain.

## Plan and rule

1. **Oracle (Mac and one short C3D job; truth labels only):** a taxa file from truth (each
   labelled contig gets its genome's species, genus and family from CAMI's taxonomy; chimeric,
   ambiguous and unaligned contigs get none). Arms on Oral's real assembly: split and clean at
   species and at genus on the default's bins (offline); candidates at species, genus and
   species + genus (product runs); candidates + split.
   **Gate:** the best oracle arm must add at least +8 NC (73 → 81) or +8 Q; otherwise E069's
   taxonomy part stops and is reported.
2. **Real labels:** Metabuli 1.2.0 + GTDB R226 (`gtdb226`, 378 GB) on every contig of Oral's and
   marine's real assemblies, one self-stopping n2-highmem-32 Spot job with one database fetch
   (E056's script; about $5). *Not run:* `hrom` (Human Reference Oral Microbiome, 42 GB). The
   owner (2026-12-17): the binner is for every kind of sample, so a habitat database answers
   the wrong question. The binner takes a taxa file from any classifier and database; if the
   mode wins, affordability is a separate question for a smaller general database (e.g.
   Metabuli's GTDB R220 build, 117 GB) or a cheaper classifier. Report label consistency (majority-mapped, as E055) and the reference's overlap (median
   species score).
3. **Decision with real labels, on the arm the oracle and Oral's real labels pick:**
   - **keep** if on Oral's real assembly NC ≥ 78, or NC ≥ 73 with MQ ≥ 118 or Q +4; and real
     NC ≥ 66 and purity ≥ 0.8434; *and* on marine's real assembly (holdout, scored once) NC ≥ 86
     with NC, MQ or Q above the default's; *and* on the gold-standard GI and Oral NC ≥ 188 and
     ≥ 251 (the default's 190 and 253, minus 2);
   - **modify** if Oral's real assembly passes but marine or a gold site does not: keep only the
     use that holds everywhere, or none;
   - **drop** if Oral's real assembly does not pass.
   **What keep means** (the owner, 2026-12-17: the default must stay affordable): the mechanism
   becomes the default's behaviour *when the user gives a taxa file*; without one the default
   stays reference-free and unchanged. Both are reported, and every reference-assisted number
   names its database and its overlap with the benchmark (D048). Marine's gold standard has no
   taxa file; it gets one (one more Metabuli run) only for a winner, after asking the owner if
   it would pass the $10.
4. **DNA-model arm (cheap probe first):** DNABERT-S embeddings for contigs of Oral-real samples
   S6, S16, S18, scored with E067's kNN protocol (`rep67.py`: share of each labelled contig's 10
   nearest labelled neighbours in its sample from its genome). **Gate:** v0's features +
   DNABERT-S must reach ≥ 0.919 (v0's 0.899 + 0.02), or DNABERT-S must separate E067's merged
   pairs (`sep67.py`) better than TNF by AUC 0.02 with TNF + depth + DNABERT-S above TNF + depth.
   Otherwise the arm stops. Passing would need embeddings of all 1.25 M contigs, a GPU job, and
   the owner's go before it.
   *Sizing (2026-12-17, before any embedding):* DNABERT-S runs at about 0.7 windows of 2 kb per
   second on the Mac's CPU, so the probe embeds one sample (S6: 28,414 contigs ≥ 1 kb, at most
   two 2-kb windows each, about 43,000 windows) on a 16-core T2D Spot VM, and `probe69.py`
   compares spaces fixed in advance on the same contigs: the gate is `raw` + 0.02 overall (raw
   is recomputed on S6), or + 0.03 on the 1–2.5 kb contigs, which are embedded whole (longer
   ones only in part, so the overall share understates DNABERT-S on them).
5. Verdict, docs, STATE; commit, push; recommend the next prompt.

**Cost estimate:** Metabuli job about $5; product runs on C3D about $1–2; the DNABERT-S probe
under $1 (CPU). Within the $10 approval.

**Rule restated against the product's own baseline (2026-12-17, before any real-label run).**
A from-scratch run of the default with E069's code (`E069-default`, run
`20261217T175137Z-4ff6a9`) gives 73 NC like E066's logged pass, but its bins differ in detail:
real NC 67 (66), MQ 107 (113), Q 89.3 (93.2), purity 0.8478 (0.8484). Every arm that needs a
product run is compared with it, so step 3's thresholds become: NC ≥ 78, or NC ≥ 73 with
MQ ≥ 112 or Q ≥ 93.3; real NC ≥ 67; purity ≥ 0.8428. The gold-standard and marine thresholds
are unchanged. Offline arms on E066's bins keep E066's numbers as their base.

## Research (2026-12-17)

- **Çelikkanat et al. (NeurIPS 2024), "k-mer profiles match genome foundation models":** the
  setup is DNABERT-S's benchmark: sequences of 2.5–10 kb from CAMI II marine and plant genomes
  and fungal/viral references, *composition only* (no coverage), clustered by a modified
  k-medoid, counted as species with F1 > 0.9. Their small nonlinear 4-mer model (trained on
  DNABERT-S's 22 M GenBank pairs) matches DNABERT-S there; the plain 4-mer profile beats
  HyenaDNA and DNABERT-2 but not DNABERT-S. It says nothing about adding coverage, about
  contigs of 1–2.5 kb (where v0's TNF is weakest, kNN share 0.52), or about strains (the authors
  name strains as harder). E067's citation stretched it: it does not show that a pretrained
  model cannot help v0. UncertainGen (same group, NeurIPS 2026) adds per-sequence uncertainty,
  same setup; neither releases weights.
- **Which DNA model to probe:** DNABERT-S (117 M parameters, contrastive species-aware training
  on GenBank genomes, open weights) is the only one designed and evaluated for species
  separation of sequences. GenomeOcean (100 M / 500 M / 4 B, generative, trained on metagenomic
  assemblies) reaches ARI 0.32 at 4 B on a species-clustering benchmark without fine-tuning; its
  embeddings are not trained for this. GenomeFace (composition network trained on 43,000
  genomes) needs CUDA and has no public repository. TaxDistill (arXiv 2026) uses GenomeOcean as
  a teacher to correct Metabuli/MMseqs2 contig labels (GI species F1 0.909 → 0.935): a way deep
  learning can sharpen the reference-assisted path rather than composition.
- **Reference-assisted state of the art:** TaxVAMB (bioRxiv 2024) reports about 40% more NC than
  the next binner on CAMI II's human sites with labels from any classifier; Taxometer refines
  labels with VAMB's features. Metabuli's prebuilt databases: `gtdb226` 378 GB, `gtdb232` 744 GB,
  `refseq_standard` 111 GB (returns CAMI's own taxids, D033), and habitat databases `hrom`
  (oral, 3,426 species, 42 GB) and `hrgm2` (gut, 4,824 species, 85 GB).

Sources: [Çelikkanat et al.](https://arxiv.org/html/2411.02125v1),
[UncertainGen](https://arxiv.org/html/2509.26116v1),
[DNABERT-S](https://academic.oup.com/bioinformatics/article/41/Supplement_1/i255/8199363),
[GenomeOcean](https://www.biorxiv.org/content/10.1101/2025.01.30.635558v1.full),
[Genome-Factory](https://arxiv.org/pdf/2509.12266), [TaxDistill](https://arxiv.org/abs/2605.28868),
[TaxVAMB](https://www.biorxiv.org/content/10.1101/2024.10.25.620172.full.pdf),
[Taxometer](https://www.biorxiv.org/content/10.1101/2023.11.23.568413.full.pdf),
[Metabuli databases](https://jaebeom-kim.github.io/metabuli-doc/databases/new-database/),
[GenomeFace](https://www.biorxiv.org/content/10.1101/2024.02.07.579326.full.pdf).

## Results

### Oracle: perfect labels split the default's finished bins (`split69.py`, `score69-*.json`)

Oral's real assembly; truth labels on 1.03 M contigs (236 species, 102 genera for its 799
genomes: many genomes share a species). Splitting is offline on finished bins; real NC = a
copy holding ≥ 90% of the genome (gains66).

| Bins | NC | Real NC | MQ | Q | Purity | Won / lost |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Default, from scratch (`E069-default`) | 73 | 67 | 107 | 89.3 | 0.848 | |
| … split by species | **83** | **77** | 116 | 101.2 | 0.868 | 10 / 0 |
| … split by genus | 79 | 73 | 112 | 95.6 | 0.855 | 6 / 0 |
| E066's logged default bins | 73 | 66 | 113 | 93.2 | 0.848 | |
| … split by species (clean: the same NC) | 83 | 76 | 122 | 105.3 | 0.869 | 10 / 0 |
| … split by genus | 79 | 72 | 117 | 99.2 | 0.855 | 6 / 0 |

- **The gate passes** (+10 NC, + 12 Q). Species labels find foreign contigs in 295 of 462 bins
  (per sample); the split makes 17 new bins and removes 10.6 Mbp.
- **The product's split (`taxonomy_split`) reproduces these bins exactly** at both ranks.

### Oracle: perfect labels as candidates (product runs), and candidates + split

| Arm (Oral's real assembly) | Run | NC | Real NC | MQ | Q | Purity | Won / lost |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| Default, from scratch | `20261217T175137Z-4ff6a9` | 73 | 67 | 107 | 89.3 | 0.848 | |
| Species candidates | `20261217T181950Z-9f0abe` | 81 | 74 | 111 | 95.0 | 0.854 | 9 / 1 |
| Species + genus candidates | `20261217T184441Z-ab2eb4` | 81 | 74 | 111 | 95.0 | 0.853 | 9 / 1 |
| Genus candidates | `20261217T190525Z-f46b4f` | 76 | 70 | 113 | 95.0 | 0.852 | 4 / 1 |
| Split by species (offline) | `20261217T182441Z-4d90f5` | 83 | 77 | 116 | 101.2 | 0.868 | 10 / 0 |
| Split by genus (offline) | `20261217T182449Z-da8316` | 79 | 73 | 112 | 95.6 | 0.855 | 6 / 0 |
| Species candidates + species split | offline | **86** | **79** | **118** | **102.8** | **0.869** | 14 / 1 |
| Species candidates + genus split | offline | 84 | 77 | 115 | 99.2 | 0.858 | 12 / 1 |

- **Both uses add, and they add to each other:** candidates (+8) complete genomes that the
  graph spread over several bins; the split (+10) cleans what selection kept mixed. Together
  +13 NC, +12 real.
- **Genus candidates add nothing beside species ones** with perfect labels; alone they give
  half. With real labels genus may still matter where species labels are inconsistent.
- The oracle candidate runs took 20–21 minutes each on a c3d-standard-16 Spot VM, like the
  default (25 minutes).

### Real labels: Metabuli 1.2.0 + GTDB R226 on Oral's real assembly (`labels69-*.json`)

Every contig ≥ 500 bp (675,581 contigs, 1.18 Gbp) in about an hour on a c3d-highmem-16 Spot
VM (job `20261217t204402z-e069-metabuli4`; three earlier attempts were reclaimed by Google).

| Rank | bp labelled | Consistent (majority-mapped) | Genome copies split (< 90% one label) |
| --- | ---: | ---: | ---: |
| Genus | 98.2% | 98.3% | 30 of 861 |
| Species | 92.0% | 97.8% | **292 of 829** |

- **Reference overlap:** Metabuli's species score over species-labelled bp is 0.90 (median;
  quartiles 0.81 and 0.96): the CAMI II genomes are in GTDB or close to it. Real samples with
  novel genomes get fewer and less certain labels.
- **Species labels divide strain-rich species:** *C. jejuni* (26 copies split), *S. suis*
  (24), *N. meningitidis* (24), *S. agalactiae*, *S. pneumoniae* (20 each): GTDB splits these
  NCBI species, and Metabuli spreads one genome's contigs over the GTDB species. Genus labels
  rarely do.

| Arm (real labels, offline split on the from-scratch default) | Run | NC | Real NC | MQ | Q | Purity | Won / lost |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| Default | `20261217T175137Z-4ff6a9` | 73 | 67 | 107 | 89.3 | 0.848 | |
| Split by species | `20261217T220209Z-5bd83f` | 71 | 66 | 111 | 93.0 | 0.868 | 5 / 7 |
| **Split by genus** | `20261217T220219Z-d065af` | **80** | **74** | 112 | 94.8 | 0.855 | 7 / 0 |

- **The genus split keeps all of its oracle gain** (79 with perfect labels): genus labels are
  as good as perfect for this use. The species split loses genomes the labels divide.

### Real labels as candidates (product runs), and the choice of arm on Oral

| Arm (Metabuli + GTDB R226 labels) | Run | NC | Real NC | MQ | Q | Purity | Won / lost |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| Default | `20261217T175137Z-4ff6a9` | 73 | 67 | 107 | 89.3 | 0.848 | |
| Species candidates | `20261217T233605Z-51a5f2` | 72 | 65 | 110 | 91.7 | 0.849 | 5 / 6 |
| Species + genus candidates | `20261218T000039Z-f03b39` | 75 | 70 | 111 | 92.1 | 0.846 | 7 / 5 |
| Species candidates + genus split | offline | 75 | 70 | 114 | 95.8 | 0.854 | 8 / 6 |
| Species + genus candidates + genus split | offline | 78 | 73 | 114 | 96.3 | 0.850 | 10 / 5 |
| **Genus split alone** | `20261217T220219Z-d065af` | **80** | **74** | 112 | 94.8 | **0.855** | **7 / 0** |

- **The taxonomy mode as built in D034 (species candidates) does not hold on a real assembly
  with real labels:** 72 against 73, five genomes won and six lost. Metabuli gives these
  contigs 1,652 species names (the truth has 236 species), so each genome's species candidate
  is fragmented, and selection by markers, which misses real assemblies' mixing (E067), takes
  some that lose genomes. With perfect labels the same candidates gave +8.
- **The genus split alone is the arm:** most NC and real NC, none lost, and the best purity.
  It passes step 3's design bar on Oral (NC ≥ 78; real NC ≥ 67; purity ≥ 0.8428). Config
  `configs/e069-gsplit.yaml`.

### Regression check on the gold standard (offline on E065's logged default bins)

| Site | Run | NC | NC ≥ 2 kb | MQ | Q | Purity |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Gastrointestinal, default | `20261218T002839Z-6039d5` | 190 | 196 | 211 | 203.9 | 0.981 |
| … genus split | `20261218T002847Z-f756e6` | **194** | 201 | 216 | 209.5 | 0.984 |
| Oral, default | `20261218T003140Z-6e0e85` | 253 | 269 | 307 | 284.5 | 0.953 |
| … genus split | `20261218T003234Z-f4d9ac` | **256** | 276 | 312 | 291.9 | 0.957 |

Labels from E056's Metabuli runs (contigs ≥ 1 kb). Both sites gain on every measure, against
the rule's floor of 188 and 251.

### The DNA-model probe: DNABERT-S on sample S6 (`probe69-cami2-oral-megahit.json`)

28,414 contigs ≥ 1 kb (two 2-kb windows at most each; 45 minutes of a t2d-standard-16 Spot VM
for the last of four attempts, three reclaimed; the chunks saved along the way carried over).
Share of each labelled contig's 10 nearest labelled neighbours in S6 from its genome:

| Space | All | 1–2.5 kb | 2.5–5 kb | ≥ 5 kb |
| --- | ---: | ---: | ---: | ---: |
| v0's features (TNF + depth) | **0.925** | 0.929 | 0.945 | **0.857** |
| TNF alone | 0.648 | 0.610 | 0.709 | 0.702 |
| Depth alone | 0.818 | 0.813 | 0.838 | 0.798 |
| DNABERT-S alone (cosine) | 0.657 | 0.630 | 0.743 | 0.599 |
| DNABERT-S in place of TNF | 0.922 | 0.927 | 0.943 | 0.854 |
| v0's features + DNABERT-S | 0.928 | **0.934** | **0.946** | 0.856 |

**The gate fails** (+0.003 overall against +0.02; +0.004 on 1–2.5 kb against +0.03), so the arm
stops: no full-site embedding and no GPU job.
- **As composition, DNABERT-S is barely better than 4-mers** where both see the whole contig
  (+0.02 at 1–2.5 kb, +0.03 at 2.5–5 kb), and worse on long contigs, of which it sees 4 kb.
  This is Çelikkanat et al.'s result carried over to real contigs: a pretrained species-aware
  model and a 4-mer profile hold nearly the same composition information.
- **Beside depth, composition matters little either way:** depth alone reaches 0.818 and
  v0's TNF + depth 0.925; the errors left are between genomes whose depth and composition
  both agree (E059, E067), which a better composition model does not reach.
- Cost: 117 M parameters, about 5 contigs per second on 16 CPU cores; a whole site (1.25 M
  contigs) would take about 70 CPU-hours or a GPU.

### Holdout: the genus split on marine's real assembly (scored once, `score69-cami2-marine-megahit.json`)

Metabuli + GTDB R226 labels from the same job as Oral's (every contig ≥ 500 bp; 100 minutes of
classification). The default from scratch with E069's code (`E069-default`, 97 minutes on a
c3d-highmem-16 Spot VM), then the genus split offline on its bins (`split69.py`, 1 minute).

| Arm (marine's real assembly) | Run | NC | Real NC | MQ | Q | Purity | Assigned | Won / lost |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Default | `20261218T002058Z-259204` | **90** | 78 | 109 | 93.5 | 0.907 | 0.589 | |
| Genus split | `20261218T021802Z-18b9f3` | 89 | 78 | **112** | **97.6** | **0.917** | 0.581 | 2 / 3 |

- **The holdout passes the rule** (NC ≥ 86 with MQ or Q above the default's): MQ +3, Q +4.1,
  purity +0.010, real NC equal (3 won, 3 lost). NC itself falls by one. At ≥ 2 kb: NC 99 → 100.
- The split finds more than one genus in 781 of 932 bins (per sample), makes 30 new bins,
  moves 10.8 Mbp into them and unbins 32.0 Mbp.
- **The labels are as good as Oral's** (`labels69-cami2-marine-megahit.json`): 98.1% of bp
  carry a genus, 99.2% of it the genome's majority genus; species 91.6% and 97.8%; median
  species score 0.90. Only 64 of 1,795 genome copies are split by genus.
- **Every genome lost is a labelling error on a genome without a close reference, not a
  mixture** (`lost69.py`, `lost69-cami2-marine-megahit.json`). Each sat in a nearly pure bin
  (98–100% of the bin's bp), and 10–13% of its own bp carried other genera, which the split
  took away, dropping it below 90% completeness:
  - Otu150.0 (Flavobacteriaceae, no genus in CAMI's taxonomy): 38 genera on its contigs;
    325 kb unbinned.
  - Otu76.0 (*Chryseobacterium*, no species): 9 genera; 269 kb moved to a new bin, 138 kb
    unbinned.
  - Otu870 (*Chlorobium phaeobacteroides*, a genus GTDB redraws): 21 genera; 331 kb unbinned.
  So the split's risk is the novel genome, whose contigs scatter over many distant labels, and
  real samples hold many more of them than CAMI II. A guard would act only on a foreign label
  that forms a coherent group (a mixture's partner carries one label; a novel genome's
  scatter carries dozens, each small). Marine has now been seen, so such a guard needs a fresh
  holdout: it is a follow-up, not part of this verdict.

**Marine's gold standard (written 2026-12-18, before its result).** Step 3's rule names only
GI's and Oral's gold standard; marine's gets a taxa file only for a winner. The split is one,
so marine's gold standard is checked like the other two: NC ≥ 297 (E065's 299 minus 2) on
E065's logged default bins (`E065-joint-e2e`, run `20261212T232303Z-f2291a`), with Metabuli on
contigs ≥ 1 kb as E056 did for the other gold sites (job `20261218t022527z-e069-gold`). The
same job runs the product end to end on Oral's real assembly (`configs/e069-gsplit.yaml`,
`--taxonomy` with Metabuli's labels), which should match the offline 80 NC up to the
from-scratch run's own variation.

### Marine's gold standard and the product run (job `20261218t022527z-e069-gold`)

Metabuli + GTDB R226 on marine's gold-standard contigs ≥ 1 kb: 2 h 29 min of classification on
a c3d-highmem-16 Spot VM (74 GB of memory used), after 12 minutes to download the database
(298 GB) and 10 to unpack it. Then the genus split offline on E065's logged default bins.

| Marine, gold standard | Run | NC | MQ | Q | Purity | Assigned |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Default (E065's bins, rescored) | `20261218T055017Z-5feafe` | 299 | 356 | 326.8 | 0.986 | 0.669 |
| Genus split | `20261218T055210Z-2616b9` | **301** | **358** | **328.1** | **0.989** | 0.666 |

- **It passes** (NC ≥ 297). More than one genus in 1,001 of 2,690 bins (per sample); 33 new
  bins; 19.3 Mbp moved into them, 32.6 Mbp unbinned.
- **The product end to end on Oral's real assembly** (`configs/e069-gsplit.yaml`,
  `--taxonomy` with Metabuli's labels; run `20261218T022730Z-49be87`): 80 NC, MQ 112, Q 94.8,
  purity 0.855, and its 293 bins are identical to the offline split of the from-scratch
  default. The default is reproducible from scratch, and the product's split is `split69.py`'s.
  The split takes 1.2 seconds of the 24-minute run.

## Verdict and next

**Keep, as the opt-in reference-assisted mode (D049).** Every check of the rule written before
the runs passes:

| Check | Threshold | Result |
| --- | --- | --- |
| Oral, real assembly (design): NC; real NC; purity | ≥ 78; ≥ 67; ≥ 0.8428 | **80; 74; 0.855** |
| Marine, real assembly (holdout, once) | NC ≥ 86, and NC, MQ or Q above the default | 89; MQ 112 > 109, Q 97.6 > 93.5 |
| GI, gold standard | NC ≥ 188 | 194 |
| Oral, gold standard | NC ≥ 251 | 256 |
| Marine, gold standard | NC ≥ 297 | 301 |

- **Over both tiers:** the gold-standard suite goes from 742 to 751 NC, the real-assembly tier
  from 163 to 169. MQ, Q and purity rise on all five sites. The only loss is one NC on marine's
  real assembly, where three genomes without a close reference lose their scattered contigs.
- **What keep means** (the owner, 2026-12-17: the default must stay affordable).
  `configs/taxonomy.yaml` (digest `8b19dd4b9682`, the same settings as `e069-gsplit.yaml`) is
  the default plus the genus split. A test keeps it equal to the default apart from the split.
  It needs a taxa file. `configs/default.yaml` is unchanged and reference-free.
- **The taxonomy mode changes:** the genus split replaces D034's species candidates. With real
  labels on a real assembly those candidates do not hold (72 against 73). `taxonomy_candidates`
  stays in `src` off by default: with perfect labels it is the best use (+8; +13 with the
  split), so better labels could revive it.
- **Limits.**
  - **Reference overlap.** CAMI II's genomes are in GTDB or close to it (median species score
    0.90). Real samples hold more novel genomes, which is the split's failure mode (marine's
    three losses). On real samples this gain is an upper bound until a real cohort measures it.
  - **Cost of the labels.** Metabuli with GTDB R226 is a 378 GB database (298 GB to download).
    Classifying a site of 10 samples took 1–2.5 hours on 16 vCPUs. The split itself is free.
- **DNABERT-S** fails its probe gate: next to depth, a pretrained species-aware model holds
  about what 4-mers hold.

**Cost:** about $5 of the $10 approval, estimated from machine hours, reclaimed attempts included.

**Next.**
1. **A real cohort scored with CheckM2 (E070).** Every decision since E066 rests on CAMI II's
   simulated reads, and the split's risk, novel genomes, can only be measured on real samples.
   A candidate is Han et al. 2025's Human gut II (PRJNA820119). They benchmarked 13 binners on it
   with CheckM2 and published the bins.
2. **Follow-ups:**
   - a label-coherence guard for the split, which acts only on a foreign genus that forms one
     group; it needs a fresh holdout;
   - completing the cleaned bins (E067: together they recover 40 of the 51 lost real genomes,
     cleaning alone 14);
   - better labels, so that species candidates work (the oracle's 86 against 80). This is the
     deep-learning candidate: label refinement from depth and composition, as Taxometer does
     and as TaxDistill does with a DNA language model.
