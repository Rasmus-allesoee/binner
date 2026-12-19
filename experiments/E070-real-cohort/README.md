# E070 — A real human-gut cohort scored with CheckM2

Status: running (2026-12-18)
Branch: `exp/E070-real-cohort` · Dataset: `prjna820119-megahit` (new dev card, real reads, no
truth)

## Question

Every decision so far rests on CAMI II's simulated reads. They differ from their genomes at 3.2%
of bases (E066), and CAMI II's genomes are in GTDB or close to it (median species score 0.90,
E069). On real reads from a modern sequencer we do not know:

1. **How far the default's lead over SemiBin2 holds.** On CAMI II it is 742 against 431 NC on the
   gold standard and 73 against 41 on Oral's real assembly (D046).
2. **What the genus split costs on novel genomes.** D049 kept it as the opt-in mode
   (`configs/taxonomy.yaml`). On marine's real assembly its only losses were nearly pure bins of
   genomes without a close reference, whose contigs scattered over 9–38 genera. Real samples
   hold more such genomes.

Two diagnostics ride along, because a real cohort is where they can be seen:

3. **Does the pooled pass (D045–D046) help across individuals?** In CAMI II every sample holds
   the same strains. In a cross-sectional cohort each person carries their own strains, which
   the tolerant linker could merge.
4. **Where do the default's bins fall short of NC?** Without truth, CheckM2's
   completeness–contamination grid shows whether near misses are contaminated (cleaning) or
   incomplete (completing). That points at the next upgrade.

## Data

- **Cohort:** Han et al. 2025 (Nat Commun 16:2865)'s Human gut II: stool of 30 healthy
  volunteers (Chen et al. 2022, BioProject PRJNA820119), Illumina NovaSeq 6000 paired-end,
  collected 2019-11. The paper's 30 runs are SRR18491179 … SRR18490967 (its Supplementary Table 5;
  samples CD1–CD30, 5.9–11.7 Gbp each, 120 GB of fastq in all).
- **Han et al.'s assemblies are not shared** (their Zenodo record 14535874 holds bins and CheckM2
  tables only), so their bins cannot be scored on our contigs. We assemble the samples ourselves
  and run every binner on the same contigs. Their numbers are quoted below as published context
  only.
- **Subset, chosen before any run:** the first k of a seeded permutation of the paper's 30
  (`numpy.random.default_rng(70).permutation(30)` over Supplementary Table 5's order):
  CD7, CD3, CD20, CD25, CD9, CD30, CD24, CD10, CD26, CD5, … Samples are named D<n> after CD<n>
  (contig ids `D7C123`, separator `C`). The first two time the pipeline; then k = 8, or k = 6 if
  eight would not fit the budget.
- **Download:** from NCBI's SRA mirror on AWS (`sra-pub-run-odp`), converted by `fasterq-dump`;
  each run's bases must equal ENA's base count (`runs70.tsv`). From the VM, EBI's hosts throttle
  this cloud address: HTTPS was refused after a first request (`net70.sh`, job
  `20261218t143735z-e070-net`), and over FTP one file arrived with the wrong md5 and the next
  was refused (job `20261218t144230z-e070-time`).
- **Protocol** (Han et al.'s, Methods): fastp `-q 20 --length_required 100
  --low_complexity_filter` (with adapter detection for pairs), MEGAHIT 1.2.9 per sample with
  default settings. Differences, all applied equally to every arm:
  - fastp 1.x, not 0.23.4;
  - no host-read removal (it needs an hg38 index, not in this approval; human reads in stool
    are a small share and barely assemble);
  - the dataset keeps every MEGAHIT contig, as the CAMI real-assembly cards do; each binner
    applies its own length rule (ours reads from 500 bp, SemiBin2 1,000 or 2,500 bp; Han et al.
    gave every binner contigs ≥ 1 kb);
  - depth is D039's `sam` route (strobealign), not Bowtie2; SemiBin2 gets its documented
    split-contig depth (E047).

## Arms

| Arm | What | Cost |
| --- | --- | --- |
| A. Default | `configs/default.yaml` (D046), product run | binner run |
| B. Taxonomy mode | `configs/taxonomy.yaml` (D049): the product's genus split on A's bins, with Metabuli 1.2.0 + GTDB R226 labels | Metabuli on the VM |
| C. No pooled pass | `configs/e063.yaml` (D043): the default without the pooled pass (diagnostic) | binner run |
| D. SemiBin2 | its multi-sample workflow (generate_sequence_features_multi, train_self and bin_short per sample), as E066 ran it | about 2 h |

COMEBin is left out. This approval covers CPU time only, and on CPU COMEBin did not finish within
two weeks on Han et al.'s short-read sludge data (their Supplementary Table 6; 670 minutes per
sample on a GPU). MetaBAT2 is left out too: the harness gives it the card's depth table, whose
per-assembly EM columns it would read as samples, and its own depth would need another mapping
pass.

## Measures (written before any scoring run)

Scored by CheckM2 1.1.0 (the current release; Han et al. used 1.0.2, whose package pins Python
3.8) with its own database, the same version and database for every arm: Zenodo record 14897628
(version 3, 2025-02-20; `checkm2_database.tar.gz` md5 07c10655620843b517d0df0c160d911f;
`uniref100.KO.1.dmnd`, 2.9 GB, md5 4db58455c51ff15804b6b8e19ff99f58), kept in the bucket at
`binner/refs/checkm2/`. `checkm2 testrun` with it matches the README's values (job
`20261218t144230z-e070-time`). `binbench` gains a
CheckM2 scorer for cards without truth. Bins under 200 kb are not scored (they count as neither
NC nor MQ; no genome under 222 kb can be 90% complete in them).

- **NC bins** (completeness > 90%, contamination < 5%), summed over samples: the headline, as in
  Han et al. A genome found in two samples counts twice.
- **MQ bins** (> 50%, < 10%).
- **Q:** over MQ bins, completeness − 5 × contamination (as fractions), summed. Only MQ bins
  count, so splitting a genome into fragments cannot raise it.
- **The grid:** completeness (> 90, 70–90, 50–70) × contamination (< 5, 5–10, ≥ 10).
- **Distinct species:** the NC bins of all arms together, clustered at 95% ANI (skani 0.4.0,
  greedy by quality); each arm counts the clusters it reaches.
- Bins, bp in scored bins, share of the assembly binned, wall time and peak memory.
- For the split: per changed bin, its CheckM2 before and after, and its labels' novelty (share of
  bp labelled at genus and species, Metabuli's scores) and kind, by genus shares of its labelled
  bp: a *mixture* if one foreign genus holds ≥ 5%; *scatter* if the foreign genera hold ≥ 5%
  together but none alone does (E069's novel genomes); *trace* if they hold < 5% together.

## Rule (written before any scoring run)

**Q1, the lead over SemiBin2** (A against D, NC bins):
- *holds* if A ≥ 1.20 × D. For scale, COMEBin's lead over SemiBin2 in Han et al.'s Human gut II
  is 1.21 (1,187 against 977), and ours on Oral's real assembly 1.78.
- *narrows* if 1.00 ≤ A/D < 1.20;
- *is lost* if A < D.

If SemiBin2 gets fewer than 12 NC bins per sample (half of Han et al.'s single-sample SemiBin2,
741 over 30 samples), our SemiBin2 run is suspect and is checked before Q1 is read.
What follows: *holds*: the next upgrade targets the default, chosen from Q4 and E067. *Narrows*:
the next experiment starts with the genomes SemiBin2 gets and we miss. *Lost*: the next
experiment diagnoses why before any new mechanism.

**Q2, the genus split** (B against A):
- *keep* (D049 stands) if NC_B ≥ NC_A and Q_B ≥ Q_A.
- Otherwise, look at the NC bins of A that the split costs (no part of them NC after it):
  - *modify* if most of them are scatter or trace: their foreign labels form no coherent group,
    so a label-coherence guard (act only on a foreign genus holding a real share of the bin)
    would have left them. The mode stays opt-in with this caveat, and the guard is its next
    step.
  - *drop* if most of them are mixtures. The split then removes coherent foreign groups that
    CheckM2 counts as the genome's own on real data: `configs/taxonomy.yaml` loses the split
    (D049 revised).
  - *Revised before any run (2026-12-18):* the first version called a bin scatter when no foreign
    genus held 5%. A smoke test of `diag70.py` on CAMI II's Oral bins (no E070 data) put 314 of
    330 changed bins there, because nearly every bin carries a trace of foreign labels. The
    three kinds split those bins 294 trace, 20 scatter, 16 mixture.

**Q3, the pooled pass** (A against C): no decision from one cohort. If C has at least as many NC
bins as A, the pass's value on real cohorts becomes the next experiment's first question. The
run's calibrated tolerance is reported (CAMI II's reads gave 0.7–1.0%; modern reads should give
less).

**Q4, near misses** (A and D): contaminated near misses (completeness > 90, contamination 5–10)
against incomplete ones (completeness 70–90, contamination < 5). The larger class names the next
default upgrade (cleaning or completing; E067's 40 real genomes need both).

## Budget

Approved: up to $10 of C3D Spot time (c3d-highmem-16, about $0.235 an hour), plus the cohort's
reads, the CheckM2 database and GTDB R226 (on a temporary job disk). Estimate for eight samples:
assembly about 10 hours, depth and split depth 3–4, the binners 4–5, Metabuli 3 with its
780 GB disk, CheckM2 1–2: about $6–7. The two-sample timing decides between eight and six
samples.

## Published context (not comparable)

Han et al.'s Human gut II, short reads, multi-sample binning of 30 samples, NC bins (their
Supplementary Fig. 2k, CheckM2 1.0.2, their assemblies, contigs ≥ 1 kb, Bowtie2):
COMEBin 1,187, Binny 1,119, MetaBinner 988, SemiBin2 977, VAMB 959, CLMB 885, MetaDecoder 872,
MaxBin 2 840, MetaBAT2 703. Multi-sample binning gave 82% more NC bins than single-sample
binning (median 968 against 531). Our counts come from 8 (or 6) samples on our own assemblies,
so only ratios between binners can be set beside theirs.

## Research notes for the next upgrade (not part of E070's rule)

- **A gene-content quality estimate inside selection.** E067: on real assemblies v0's marker
  estimate misses most mixing (3 of 21 impure lost bins flagged at ≥ 5%), because true copies
  that are 90%+ assembled score only 52–72% marker completeness, so a merged genome adds
  markers without duplicating them. CheckM2 predicts completeness and contamination from KO
  counts, pathway and module completeness and amino-acid metadata, trained to work on
  incomplete genomes.
- **Binette** (bioRxiv 2024.04.20.585171; JOSS 10.21105/joss.06782; GPL-3.0) shows it can be
  cheap: pyrodigal and DIAMOND (CheckM2's database, `--id 30`, query and subject cover 80) run
  once for all contigs; each candidate bin's CheckM2 feature vector is a sparse product of a
  bin × contig matrix with per-contig KO counts; CheckM2's general (gradient boosting) and
  specific (neural network) models then score candidates in batches of 500
  (`binette/bin_quality.py`). Binette builds intersections, differences and unions of input
  bins and keeps the best by completeness − 2 × contamination; on CAMI II mouse gut it gave
  367 NC against DAS Tool's 334 (AMBER, truth).
- **But candidate-level surgery has little room on real assemblies** (`ops70.py`, truth, Oral's
  real assembly, the default's run `20261217T175137Z-4ff6a9`). For the 666 genome copies the
  default does not make NC, a perfect selector over Binette-style candidates (every
  intersection, difference and union of two overlapping candidates of one sample, pool or final
  bins) adds at most +6 NC and +5 real NC (73 → 79; conflicts ignored, so an upper bound):
  the pool +2 (+3 real), intersections nothing more, differences +5, unions +3. The lost
  genomes need single contigs removed and added (E067: +40 real from cleaning and completing),
  not whole candidates recombined. A gene-content estimator that only re-selects or recombines
  candidates is therefore not the upgrade; one that decides contig-level eviction and
  recruitment might be.
- **Reference-free cleaning from TNF and depth has no route on real assemblies** (truth, the
  same run; 83 lost copies whose best bin holds > 90% of them; perfect cleaning +31 NC, +14
  real):
  - *unsupervised splits* (`split70.py`): weighted k-means (k = 2–4) on v0's features inside
    each bin, with a perfect choice of clusters, rescues 3 NC (3 real). A truth-free rule (keep
    the larger half when the silhouette ≥ t) always loses on net: t = 0.25 wins 1 and breaks 9;
    t = 0.4 wins 0 and breaks 2. E061 found the same on the gold standard.
  - *reassignment* (`home70.py`): only 1.5% of those bins' foreign bp (0.86 of 56.7 Mbp)
    belongs to a genome with its own bin in the sample; moving it home rescues 1 genome. The
    partners are unbinned genomes, so a classifier of the sample's bins (E063's recruiter run
    backwards) has nowhere to move them.
  - *gene-content conflicts* (`ko70.py`): CheckM2's KO annotation (pyrodigal, DIAMOND 2.1.11
    with CheckM2's settings; 288,589 of 777,944 proteins hit) of the 75 mixed bins and the 196
    NC bins; 482 KOs are single-copy in the NC bins (present in ≥ 30%, once in ≥ 90%). In the
    mixed bins, contigs sharing such a KO touch only 15% of the foreign bp (7.3 of 48.2 Mbp),
    and as much of the bins' own bp (15.0 Mbp); 542 of 1,036 conflicts join two contigs of the
    same genome. Likely cause: MEGAHIT keeps both paths of a bubble, so a single-copy gene
    appears twice in one genome (also why markers misjudge real assemblies). CAMI II's 3.2%
    read errors may inflate those bubbles; a CheckM2-NC bin's duplicated single-copy KOs on the
    real cohort would show it.
  - The information is there only with labels (E067: AUC 0.976 inside bins). The one
    truth-free label source that works is taxonomy (the genus split, D049).
- **Label refinement (Taxometer, TaxVAMB; bioRxiv 2023.11.23.568413 and 2024.10.25.620172;
  MIT, in the VAMB repository).** Taxometer trains a 4-layer network per dataset on TNF and
  abundance, with a hierarchical loss over the classifier's own labels, and relabels every
  contig (10–120 CPU minutes). On CAMI II human data it does not improve Metabuli (already
  > 94.8% right; F1 change < 0.002); on less-known communities it removes wrong labels
  (rhizosphere, Metabuli: wrong species labels 37.6% → 15.4%). For a deleted species it always
  kept the genus right but often named a related species. TaxVAMB bins with the refined labels:
  +40% NC on CAMI II (reference overlap) and +25% over SemiBin2 on real long-read human gut.
  For our taxonomy mode, refinement could make a novel genome's scattered genus labels coherent
  (the split's failure mode, E069) and species labels usable for candidates (perfect species
  labels reach 86 on Oral's real assembly against the split's 80).
- **Circularity:** a binner that selects by CheckM2 looks better when CheckM2 scores it. Such a
  mechanism can only be judged by truth (the CAMI tiers), never by a CheckM2-scored cohort.
- **Benchmarks:** Han et al. 2025 and Yazhini et al. 2025 rank COMEBin and SemiBin2 top;
  Yazhini et al. find post-binning reassembly improves low-coverage bins. QuickBin (2026)
  reports SemiBin2 failing on 10% and COMEBin on 43% of 297 samples.
- **Scan of tools, 2026-12-18** (while the arms ran). No new short-read binner clearly beats
  COMEBin or SemiBin2. Relevant to the upgrade after E070:
  - *Refiners that work on contigs, not whole bins:* BASALT (Nat Commun 2024) refines the bins
    of several binners by removing outlier contigs (coverage and TNF) and filling gaps from the
    reads; BinSPreader refines bins along the assembly graph (it needs the graph, which our
    MEGAHIT runs did not keep). Both act at the level E067 and `ops70.py` call for.
  - *PlasMAAG* (now Nature Biotechnology 2026): an assembly–alignment graph across samples,
    the closest relative of the pooled pass, used as a graph signal for a VAE.
  - *CompleteBin* (bioRxiv 2025): a pretrained DNA language model with dynamic contrastive
    learning for short contigs; no independent benchmark yet.

## Results

(pending)
