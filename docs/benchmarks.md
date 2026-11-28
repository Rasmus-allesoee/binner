# Benchmarks

How we measure progress and compare with published binners. The protocol was
settled on 2026-11-28 in milestone 1 step 3 ([D023](decisions.md)). The last
section lists what the papers leave open.

**Sources.** Paper citations give the section and a line in the local markdown
copy under `agent_context/papers/bin_tools/` (the owner's, not in Git), plus
the DOI:
- VAMB: Nissen et al. 2021, doi 10.1038/s41587-020-00777-4;
- SemiBin2: Pan et al. 2023, doi 10.1093/bioinformatics/btad209;
- COMEBin: Wang et al. 2024, doi 10.1038/s41467-023-44290-z;
- GenomeFace: bioRxiv 2024, doi 10.1101/2024.02.07.579326;
- TaxVAMB: Kutuzova et al. 2026, doi 10.1038/s41587-026-03098-0.

## Metrics

Computed by `binbench` (`src/binbench/metrics.py`) from contig-to-genome truth,
in the style of AMBER, the CAMI evaluator:

- **purity** of a bin: bp of its majority genome / bin bp. Contamination is
  1 − purity.
- **completeness**: bp of the majority genome in the bin / that genome's size.
  The size is the genome's total bp in the scored universe of the assembly
  (assembly-conditional), which is what AMBER does. AMBER sums the gold
  standard's sequence lengths per genome
  (`agent_context/tools_repo/AMBER_evaluation/cami_amber/precision_recall_per_bin.py:29`).
- **NC genomes (headline)**: genomes with a bin of completeness > 90% and
  contamination < 5%, each counted once. Split two ways:
  - by the recovering bin: `nc_single_contig` and `nc_multi_contig`;
  - by the genome: `nc_fragment_required` out of `genomes_fragment_required`.
    These are the genomes whose longest contig is at most 90% of the genome, so
    no single contig can be NC. This is the main diagnostic for grouping.
- **MQ genomes**: completeness > 50% and contamination < 10%. The full grid is
  completeness 50/70/90 against contamination 5/10.
- **Secondary**: bp-weighted purity, assigned fraction of bp, runtime and peak
  memory.
- **Diagnostics, not headline**: length strata and where unrecovered bp went.
  They come from the per-bin and per-genome tables of each run.

**Thresholds: strict.**
- *Strict* (> 90%, < 5%): AMBER, SemiBin2 (Sect. 2.5, `semibin2_paper.md:173`)
  and COMEBin (`comebin_paper.md:350`).
- *Inclusive* (recall ≥ 0.9, precision ≥ 0.95): VAMB (`vamb_paper.md:109`),
  GenomeFace (`genomeface_paper.md:125`) and TaxVAMB (`taxvamb_2026_paper.md:230`).
- Only a bin exactly on a threshold differs, so we keep strict.

**Bin floor: 200 kb.**
- SemiBin2 emits only bins of at least 200 kb by default (Fig. 1 caption).
  Its benchmark ran VAMB with `--minfasta 200000` (SemiBin2_benchmark README).
- In E044 the floor changed no NC count.
- The floor is applied after the multi-split, per sample.

Real data without truth will use CheckM2. Keep those numbers apart from
truth-based ones ([lessons.md](lessons.md)).

## Scored universes: all contigs, and a common 2 kb floor

Every run is scored in two universes, both fixed here before any baseline
result exists. The dataset card's `protocol.min_contig_bp` sets the headline
universe.

1. **Headline: all contigs** (`min_contig_bp: 0`).
   - Genome size counts every gold-standard contig of the genome. This is
     AMBER's default when the gold standard is the full per-sample mapping, as
     in SemiBin2's benchmark (`python amber.py -g gsa_mapping.binning`).
   - It never penalises a tool for binning short contigs. It rewards it,
     because the resulting MAGs really are more complete (CompleteBin's claim,
     dl_binner's 500 bp floor).
   - A tool that ignores short contigs loses exactly the completeness its MAGs
     lack.
   - Contigs that no tool bins (for example < 500 bp) lower every tool's
     ceiling equally.
2. **Common floor: contigs ≥ 2,000 bp** (`--min-contig-bp 2000`).
   - This is the VAMB-family convention: VAMB and TaxVAMB bin only contigs
     > 2,000 bp (`vamb_paper.md:106`, `taxvamb_2026_paper.md:192`), and so do
     GenomeFace's case studies and LorBin (`LorBin_paper.md:286`).
   - TaxVAMB's "HQ assemblies" measure recall against exactly these input
     contigs (`taxvamb_2026_paper.md:230`), so this universe is where its
     published numbers live.
   - It isolates grouping quality on contigs every tool can see.

**Why both, and how they are used.**
- The owner's point holds: scoring only a common floor would hide a real
  advantage of tools that bin short contigs.
- Scoring only all contigs would let a tool win on short-contig recruitment
  while its grouping regresses, and would not match the VAMB-family numbers.
- So a config is promoted only if it wins NC in the all-contigs universe and
  loses no large amount in the 2 kb universe.

Each tool bins with its own documented minimum contig length (for example
CompleteBin 900 bp, COMEBin 1,000, SemiBin2 1,000 or 2,500 chosen by its rule,
VAMB 2,000). The universe is applied only at scoring. E044 and E045 used
2,500 bp as a diagnostic (SemiBin2's actual cutoff there); from now on the
common floor is 2,000 bp.

## Protocol

**Headline protocol: multi-sample binning with multi-split** on per-sample
gold-standard assemblies. Every published CAMI II human comparison except
COMEBin's uses it (table below).
1. **Sites and samples.** The CAMI II toy human short-read data have 49
   samples: Airways 10, Gastrointestinal 10, Oral 10, Skin 10, Urogenital 9.
   That is 245 Gbp of 2 × 150 bp reads with a 270 bp mean insert
   (`../dl_binner/agent_context/CAMI_II_HMB_data_description.md:12–20`).
   VAMB, SemiBin2, TaxVAMB and LorBin use all of them
   (`semibin2_paper.md:151`, `taxvamb_2026_paper.md:230`).
2. **Assemblies.** Use each sample's gold-standard assembly
   (`contigs/anonymous_gsa.fasta.gz`) and its truth (`gsa_mapping.tsv.gz`),
   not the pooled one. This follows VAMB (`vamb_paper.md:106`), SemiBin2
   (`semibin2_paper.md:169`) and TaxVAMB (`taxvamb_2026_paper.md:230`).
3. **Concatenate** the site's per-sample assemblies with sample-prefixed contig
   ids (`S6C123`), as in VAMB (`vamb_paper.md:106`), GenomeFace
   (`genomeface_paper.md:487`) and SemiBin2 `multi_easy_bin` with a separator
   (`taxvamb_2026_paper.md:220`).
4. **Map** every sample's reads to the concatenation and compute contig ×
   sample depth.
   - *Published mappers:* bwa-mem (VAMB, TaxVAMB, GenomeFace) and Bowtie2
     (SemiBin2, Sect. 2.3).
   - *Ours:* strobealign, as dl_binner measured in E024 and as VAMB's
     documentation recommends (`agent_context/tools_repo/vamb/README.md:47`).
     The mapper is shared by every tool, so the comparison stays fair; it is a
     recorded deviation.
   - *Outputs:* depth comes from strobealign's abundance mode (`--aemb`),
     which writes no alignments.
     - VAMB recommends it (`vamb/README.md:47`).
     - SemiBin2 accepts it with 5 or more samples (`SemiBin/main.py:437`).
     - MetaBAT2 reads it as external coverage (`--cvExt`,
       `metabat/README.md:127`).
     - Sorted BAMs are made only where a baseline needs them: COMEBin, on
       multi-split Oral.
5. **Bin** all contigs together, each tool with its documented defaults.
6. **Split** every bin by sample, then drop bins under 200 kb.
7. **Score** each sample's bins against that sample's own truth.
   - Genome size is assembly-conditional within the sample.
   - **NC counts distinct genomes:** a genome recovered as NC in any sample
     counts once. This matches SemiBin2's "distinct strains" (its
     `plot_CAMI2_benchmark.py` runs AMBER per sample) and VAMB's and
     GenomeFace's "NC strains". TaxVAMB's counts (Oral ≤ 251 of 799 genomes)
     are on the same scale.
   - Genome–sample pairs are reported as a secondary number.

**Harness gap, to fix in step 5.**
- *The problem:* today `binbench` splits bins by sample but keeps global genome
  ids. A genome present in several samples would get its size summed over all
  of them, so per-sample bins could never reach 90%.
- *The fix:* `binbench prepare` must write per-sample genome ids
  (`S6|OTU_97.x`), and the metrics must count NC as distinct genomes as well as
  genome–sample pairs, with tests.
- No multi-split dataset has been scored yet, so no reported number is affected.

**What each paper did** (CAMI II toy human, short reads):

| Paper | Assembly and binning | Min contig | Mapper, depth | Evaluator, universe | Count |
| --- | --- | --- | --- | --- | --- |
| VAMB 2021 (`vamb_paper.md:106,109`) | per-sample GSA, multi-split, 5 sites | > 2 kb | bwa-mem, `jgi_summarize_bam_contig_depths` | own tool; recall over dataset contigs (> 2 kb); ≥ 0.9 / ≥ 0.95 | NC strains |
| SemiBin2 2023 (Sect. 2.3–2.5, `semibin2_paper.md:151–173`) | per-sample GSA, `multi_easy_bin` (multi-split), 5 sites | its own rule (1,000 or 2,500 bp; `SemiBin/main.py:407`) | Bowtie2 | AMBER 2.0.2 per sample, full per-sample mapping (all contigs) | distinct HQ genera/species/strains |
| COMEBin 2024 (`comebin_paper.md:334,346`) | **pooled cross-sample GSA (co-assembly)**; GI, Airways, Skin | > 1 kb | not stated in the main text | AMBER | NC bins |
| GenomeFace 2024 (`genomeface_paper.md:487`) | concatenated per-sample GSA ("multi-assembly"); Oral excluded | not stated for CAMI | BWA-MEM, CoverM | VAMB's benchmark tool vs gold-standard bp | NC strains |
| TaxVAMB 2026 (`taxvamb_2026_paper.md:192,220,230`) | per-sample GSA, multi-split (SemiBin2 `--separator C`), 5 sites | > 2 kb | bwa-mem 0.7.15 | BinBencher 0.3.0; "assemblies" (recall vs input contigs) and "genomes" (recall vs full genome) | HQ assemblies, HQ genomes |

**Not settled by the papers** (named, not guessed):
- whether COMEBin's AMBER gold standard was filtered to its > 1 kb input;
- GenomeFace's minimum contig length on CAMI;
- TaxVAMB's bin floor and BinBencher command (paper paywalled; the benchmark
  repository does not show them);
- MetaCAT's protocol (paywalled; see the audit).

## Dev-loop protocol: MAM on one sample per dev site

Decided in D023. Headline and promotion numbers stay on multi-split.
- **MAM** (the owner's multi-against-multi from the thesis): bin one sample's
  gold-standard assembly, with all of that site's samples mapped to it.
- **Targets:** the first sample of each dev site in CAMI's order (Oral,
  Gastrointestinal, Skin). Add each site's second sample only if
  sample-to-sample noise hides differences we need to see.
- **Why:**
  - *It is small.* One sample's assembly is roughly a tenth of a site's
    concatenation. A run fits on the Mac (Intel, 16 GB), so the loop needs no
    VM.
  - *Its depth is unambiguous.* In a concatenation, reads from a genome present
    in several samples spread across its copies. The thesis measured that
    concatenated mapping keeps only 0.627 of same-sample depth, and MAM won
    66% of per-genome contests ([lessons.md](lessons.md)).
  - *It matches how real single studies are binned.* CompleteBin's
    multi-sample mode is MAM (`completebin_paper.md:220`).
- **Cost of the choice.**
  - Fewer genomes per run (Oral about 179 per sample, Gastrointestinal about
    54; Kim et al. 2026, `benchmarks/Kim_2026_paper.md:46`), so
    small differences are noise.
  - Published numbers are multi-split, so a MAM win must be confirmed on the
    multi-split dev sites before promotion.

## Datasets and roles

The cards in `datasets/` are authoritative.

| Dataset | Kind | Role | Note |
| --- | --- | --- | --- |
| CAMI II toy human Oral, multi-split | simulated, 10 per-sample GSAs | dev | dl_binner's main dev site; GenomeFace trained on it |
| CAMI II toy human Gastrointestinal, multi-split | simulated, 10 per-sample GSAs | dev | low complexity (about 54 genomes per sample) |
| CAMI II toy human Skin, multi-split | simulated, 10 per-sample GSAs | dev | shares 313 of 610 genomes with Oral |
| MAM targets: first sample of Oral, Gastrointestinal, Skin | simulated, 1 GSA + site depth | dev (fast loop) | see above |
| CAMI II toy human Airways, multi-split | simulated | **test** (sealed) | VAMB tuned hyperparameters on it (`vamb_paper.md:112`) |
| CAMI II toy human Urogenital, multi-split | simulated | **test** (sealed) | VAMB tuned on it too; 9 samples |
| CAMI III toy human gut, subjects 2–10 | simulated reads, own assemblies | **test** (realism), later | untouched |
| CAMI III toy human gut, subject 1 | simulated, MEGAHIT | dev | dl_binner E009; assembly-limited |
| `dlbinner-oral-pooled` | pooled GSA, 10-sample depth | dev (ready) | the co-assembly protocol COMEBin used; heavily inspected |
| Real human gut (to choose) | real, CheckM2 | later | real-data check |

VAMB's tuning on Airways and Urogenital may favour VAMB on our test sites; we
record that as a limitation and keep the split.

The data are at https://cami-challenge.org/datasets/toy-human-microbiome-project/
(archive `frl:6425518`). Each sample has `reads/anonymous_reads.fq.gz`,
`contigs/anonymous_gsa.fasta.gz` and `contigs/gsa_mapping.tsv.gz`. The CAMI III
*challenge* data have restricted terms and stay out of scope.

## Steps 5–6 workload and cost (estimate)

**Measured basis.** These are estimates to confirm with the step 4 pilot. They
assume the existing `e2-highmem-8` VM (8 vCPU, 64 GB, about $0.36/hour). In
dl_binner's E024 (`native-observed.json`), one Oral sample:
- was a 5.17 GB `fq.gz`;
- took 31–44 min to download from CAMI;
- took 41–43 min to map with strobealign 0.17.0 to SAM, then samtools,
  against the 1.67 Gbp pooled Oral GSA (about 5 GiB of unsorted BAM).

**How the work is arranged** to keep VM time down:
- *Downloads run while the previous sample maps.* Downloading is
  network-bound and mapping CPU-bound, so after the first sample they add
  little wall-clock time.
- *Abundance mode for depth.* `--aemb` skips writing and sorting alignments
  (time and about 5 GiB of disk per mapping). BAMs are made only for COMEBin
  on multi-split Oral. The pilot measures how much faster `--aemb` is.
- *One site at a time.* Download a site's reads (about 52 GB), run every
  mapping that needs them, keep the depth tables, then delete the reads. A
  500 GB pd-standard data disk (about $0.70/day) suffices.
- *Order.* First the Oral MAM target, so the dev loop has data within about
  a day. Then multi-split Oral (harness validation against TaxVAMB's Oral
  numbers), then Gastrointestinal and Skin, then the test sites.

| Work | VM-hours |
| --- | ---: |
| Multi-split mapping, 49 samples (downloads overlapped) | about 20–34 |
| MAM mapping, 3 dev targets × 10 samples | about 12–21 |
| First downloads, truth, depth tables, checks | about 3–6 |
| **Step 5** | **about 35–60** |
| Step 6, tier 1: SemiBin2, VAMB, MetaBAT2 on 3 dev sites and 3 MAM targets | about 20–35 |
| Step 6, tier 2: COMEBin and TaxVAMB on multi-split Oral | about 10–25 |
| Step 6, test milestone: tier 1 on Airways and Urogenital | about 10–18 |
| **Step 6** | **about 40–80** |

**What this means in time.**
- Steps 5 and 6 together are about 75–140 hours on one 8-vCPU VM (3–6 days),
  or about 1–2 days on a 32-vCPU VM at the same cost (see below).
- About six weeks remain before the credits expire on 2027-01-12. This fits
  with room for reruns, even with gaps between sessions.
- The cost is roughly $30–55 of VM time plus disks, from the credits.
- It does not block development. Jobs run unattended on the VM, while work
  continues on the Mac (harness, milestone 2 design, `dlbinner-oral-pooled`,
  then the Oral MAM target once it is ready).
- Prepared inputs (GSAs, truth, depth), not reads or BAMs, are archived to the
  bucket.

**A bigger machine, more VMs, or a GPU?** The account is a paid one with
credits, so these are open within the quotas in [cloud.md](cloud.md): 32 vCPUs
at once and one GPU.
- *Cost follows vCPU-hours, not how they are spread.* One n2-standard-32
  (32 vCPU, 128 GB, about $1.55/hour) does the work of four 8-vCPU VMs at
  about the same price. Steps 5–6 could then take about 1–2 days of wall-clock
  time instead of 3–6, for the same roughly $30–55 of credits.
- *It works only if two things hold,* which the step 4 pilot measures:
  - strobealign keeps scaling to 32 threads;
  - CAMI's server allows parallel downloads. One download stream ran at
    2–3 MB/s in E024, which alone would take about 25 hours for 255 GB.
- *Prefer one larger VM to several small ones:* the same speed-up, with no
  coordination, one set of disks and less to leave running. The runner takes
  a machine type, and step 5 picks the size from the pilot.
- *GPU:* one is allowed (T4 or L4, about $0.7–0.9/hour per VM). Use it only
  for learning baselines (COMEBin, CompleteBin, TaxVAMB) if their CPU runs are
  too slow. Mapping, the dominant cost, gains nothing from it.
- *Spending past the credits is real money.* Estimate every large job against
  the remaining credits first, and ask the owner when in doubt.

## Published numbers

Labelled as published. None of them has been reproduced in our harness yet.
The papers differ in protocol, evaluator, universe and tool version, so compare
numbers only within one row group. Values marked ≈ are read from bar heights
(no printed value, about ±3; SemiBin2's ±5 because its image is small).

**TaxVAMB 2026** (multi-split, contigs > 2 kb, BinBencher, ≥ 0.9 / ≥ 0.95).
- Oral and Urogenital are printed values in Fig. 2a/b. The full-size image is
  at `media.springernature.com/full/.../41587_2026_3098_Fig2_HTML.png`.
- Airways, Gastrointestinal and Skin come from the text
  (`taxvamb_2026_paper.md:66`); the other tools' values for those sites are
  only in Supplementary Fig. 3, which we could not read.

| Site | Metric | MetaBAT2 | MetaDecoder | COMEBin | SemiBin2 | VAMB | AVAMB | TaxVAMB (4 classifiers) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Oral | HQ assemblies | 72 | 140 | 206 | 178 | 198 | 184 | 222–251 |
| Oral | HQ genomes | 65 | 136 | 163 | 169 | 167 | 179 | 155–170 |
| Urogenital | HQ assemblies | 71 | 104 | 116 | 128 † | 124 | 127 | 142–154 |
| Urogenital | HQ genomes | 69 | 103 | 107 | 120 | 116 | 126 | 119–126 |
| Airways | HQ assemblies | | | 145 | | | | 238 |
| Gastrointestinal | HQ assemblies | | | | 160 | | | 174 |
| Skin | HQ assemblies | | | 180 | | | | 247 |

**SemiBin2 2023** (multi-split, AMBER per sample, all contigs, distinct HQ
strains; ≈ from Fig. 2a, `semibin2_paper.md:186`).

| Tool | Airways | Gastrointestinal | Oral | Skin | Urogenital |
| --- | ---: | ---: | ---: | ---: | ---: |
| SemiBin2 | ≈ 96 | ≈ 140 | ≈ 155 | ≈ 130 | ≈ 108 |
| VAMB 3.0.7 | ≈ 63 | ≈ 87 | ≈ 116 | ≈ 88 | ≈ 78 |

**VAMB 2021** (multi-split, > 2 kb, own benchmark, NC strains; ≈ from Fig. 1a,
`vamb_paper.md:33`).

| Tool | Airways | Gastrointestinal | Oral | Skin | Urogenital |
| --- | ---: | ---: | ---: | ---: | ---: |
| VAMB | ≈ 79 | ≈ 100 | ≈ 134 | ≈ 97 | ≈ 89 |
| MetaBAT2 | ≈ 40 | ≈ 76 | ≈ 73 | ≈ 65 | ≈ 69 |

**GenomeFace 2024** (concatenated GSA, VAMB benchmark tool, NC strains; ≈ from
Fig. 3a, `genomeface_paper.md:140`).

| Tool | Airways | Gastrointestinal | Skin | Urogenital |
| --- | ---: | ---: | ---: | ---: |
| GenomeFace | ≈ 124 | ≈ 170 | ≈ 177 | ≈ 128 |
| SemiBin2 | ≈ 103 | ≈ 149 | ≈ 142 | ≈ 115 |
| VAMB | ≈ 61 | ≈ 95 | ≈ 97 | ≈ 81 |
| MetaBAT2 | ≈ 40 | ≈ 79 | ≈ 34 | ≈ 62 |

**COMEBin 2024** (pooled GSA co-assembly, > 1 kb, AMBER, NC bins; text,
`comebin_paper.md:48`).
- COMEBin recovers 156 (Gastrointestinal), 155 (Airways) and 200 (Skin).
- The best other method recovers 135, 135 and 154; the text does not name it.

**Disagreements and cautions.**
- † TaxVAMB's text gives SemiBin2 125 HQ assemblies on Urogenital; its Fig. 2b
  prints 128.
- GenomeFace's Fig. 3 caption lists Oral among the evaluated sites, but its
  methods exclude Oral (used for training) and Fig. 3a shows Skin instead.
- The same tool differs a lot between papers:
  - MetaBAT2 on Skin: ≈ 65 (VAMB 2021) against ≈ 34 (GenomeFace).
  - VAMB on Airways: ≈ 79 against ≈ 61.
  - SemiBin2 on Oral: ≈ 155 distinct strains (its own paper) against 169 HQ
    genomes or 178 HQ assemblies (TaxVAMB).
  - VAMB on Oral: ≈ 134 (v3, 2021) against 198 (v5 with SCG reclustering,
    2026).
- Versions, evaluators and universes all differ, so no single published number
  is an exact target.
- CompleteBin's CAMI II claim (18.1% more NC than COMEBin) uses its own MEGAHIT
  assemblies, single samples and CheckM2, not truth
  (`completebin_paper.md:73,228,236`). It is not comparable.

**Harness validation rule (stated now, for step 6).**
- *Data:* multi-split Oral in the 2 kb universe, counting distinct genomes.
  This is closest to TaxVAMB's HQ assemblies, the most recent and complete
  set.
- *Pass if:*
  - our SemiBin2, COMEBin and VAMB are each within ±15% of 178, 206 and 198;
  - MetaBAT2 is the lowest of the four.
- *If not,* investigate the protocol before trusting any comparison.

## Baselines and the tool audit

**Why several baselines, not only the strongest one.**
- *There is no single strongest tool.*
  - In TaxVAMB's printed numbers, TaxVAMB leads Oral HQ assemblies (251), but
    AVAMB leads Oral HQ genomes (179).
  - COMEBin is second on Oral (206), while SemiBin2 is second on Urogenital
    (128).
  - Beating "the best" means beating the best per site and metric.
- *Validation needs several tools.* If one tool misses its published number,
  the cause could be that tool's setup or our harness. Several tools landing
  in their published order show the harness is right.
- *Their bins are evidence, not only a scoreboard.*
  - Per-genome loss accounting by tool shows where each architecture fails.
    E044 found opposite failure modes in dl_binner and SemiBin2.
  - The union and the truth-assisted ceiling of their bins are the headroom
    target. E045 showed a selector can harvest that headroom.
  - Genomes that no tool recovers form the hard set to study.
  - Their bins can also serve as candidate pools for testing our selector.
- *A cheap floor (MetaBAT2) catches harness bugs early.*

**Baselines in tiers** (run with documented settings, each in its own pixi
environment):
1. **Tier 1, everywhere:** SemiBin2, VAMB and MetaBAT2, plus our floor
   `configs/baseline-hdbscan.yaml`.
   - *Where:* every dev site (multi-split and MAM targets) and the test
     milestone.
   - *Why these:* two different strong architectures that run on CPU (a
     contrastive model with marker re-clustering, and a VAE with medoid
     clustering), plus a floor that runs in minutes.
2. **Tier 2, multi-split Oral only:** the two strongest published tools there.
   - *COMEBin:* the best without taxonomy, 206 HQ assemblies.
   - *TaxVAMB:* the best overall, 251. It is included only if its taxonomy
     step (an MMseqs2 or Metabuli database of 100 GB or more) fits the disk
     and time.
   - *Other sites:* only if a claim needs that site's best tool.
3. **Tier 3, optional:**
   - *CompleteBin:* the test case for the all-contigs universe, because it
     bins contigs down to 900 bp. It joins only if a CPU pilot on one MAM
     target finishes within about 8 VM-hours (its README: "training can run
     on CPU, but a CUDA GPU is recommended").
   - *QuickBin:* CPU-only Java in BBTools, already in
     `agent_context/tools_repo/BBTools`. It joins only if VM time remains.
   - *GenomeFace:* listed if it is runnable. Its training needs a GPU;
     inference on CPU is unverified.

**Audit** of newer binners, done 2026-11-28 from the papers in
`agent_context/papers/bin_tools/`, the tool repositories and a web search.
MetaCAT's paper is paywalled, so its entry comes from its README only. The
column that matters most for milestone 2 is how each builds, splits and refines
its candidate bins.

| Tool (venue) | Reads | CAMI II human results | CPU | How it builds, splits and refines candidate bins |
| --- | --- | --- | --- | --- |
| CompleteBin (bioRxiv 2025, doi 10.1101/2025.04.20.649691) | short | 49 samples, own MEGAHIT, single-sample, **CheckM2 only**: +96 NC (18.1%) over COMEBin summed over samples (`completebin_paper.md:73`) | training slow on CPU; GPU recommended | Transformer contrastive embedding, contigs ≥ 900 bp. **42 Leiden clusterings** (kNN k 75/100 × edge retention 50/75/100% × 7 resolutions) with cannot-links between contigs sharing a marker. Bins over 10% contamination are re-clustered (FLSpp). At 5–10%, short contigs with redundant markers are dropped. The best clusterings by NC and MQ counts are kept and dereplicated with Galah (`completebin_paper.md:202–216`). |
| QuickBin (Commun. Biol. 2026, doi 10.1038/s42003-026-10782-z) | short, long | 15 samples (3 per site), truth via GradeBins plus CheckM2; values only in figures (`QuickBin_paper.md:241,639`) | yes (Java, fast) | Greedy agglomeration within a GC × depth grid, with staged stringency. Paired-read edges link contigs. **Residue** recruits contigs of 200 bp–2.5 kb into existing bins. **Fusion** merges 5–900 kb bins into larger ones, joining split genomes. **Purification** removes contigs that no longer fit their bin, leave-one-out (`QuickBin_paper.md:141–151`). |
| LorBin (Nat. Commun. 2025, doi 10.1038/s41467-025-64916-8) | long | 49 samples, gold-standard contigs > 2 kb; long-read setting (`LorBin_paper.md:286`) | yes | Two-stage **multiscale adaptive DBSCAN and BIRCH**. Marker-based "evaluation decision models" choose which clusters to keep or re-cluster. |
| SCGBinner (bioRxiv 2026, doi 10.64898/2026.09.07.749871) | long | none on human; CAMISIM plant, marine, strain-madness | GPU used | Contrastive learning where contigs that share a single-copy marker are forced apart. **Leiden ensemble** clustering. |
| MetaCAT (Nat. Microbiol. 2026, doi 10.1038/s41564-026-02472-7) | short | unknown (paywalled) | yes; CuPy GPU optional | From the MetaDecoder group. A marker "seed" file (FragGeneScan + HMMER) guides clustering of assembly and coverage. CheckM2 evaluates clusters (`tools_repo/MetaCAT/README.md`). Details unverified. |
| DCVBin (Brief. Bioinform. 2026, doi 10.1093/bib/bbag241) | short | none | GPU (DNA language model) | Single-sample only. Language-model plus TNF features in a VAE. k-means with **k set from marker counts**. |
| REMAG (bioRxiv 2026, doi 10.64898/2026.03.05.709928) | long | none (eukaryotes) | GPU for HyenaDNA | Filters eukaryotic contigs, then Barlow Twins embedding. **Greedy iterative Leiden** with eukaryotic marker constraints. Off target for our bacterial benchmark. |
| UncertainGen (arXiv 2025, 2509.26116) | fragments | none; reference-genome benchmarks only | yes | Probabilistic (distribution) embeddings of DNA fragments. A representation idea, not a pipeline. |
| TaxVAMB (Nat. Biotechnol. 2026), already a baseline | short, long | best published (table above) | yes (`vamb_use_gpu False` in its benchmark config) | Bimodal VAE with taxonomy labels. Iterative medoid clustering, then SemiBin2's **marker-guided k-means re-clustering** of bins with duplicated markers (`taxvamb_2026_paper.md:222–226`). |

No other binner released in 2026 with CAMI II human results turned up. A web
search found the TaxVAMB and QuickBin papers and the Kim et al. 2026 benchmark
(`benchmarks/Kim_2026_paper.md`), which is not a new binner.

**What the audit means for milestone 2's candidate generation** (E045 made it
the lever):
1. **Many clusterings, then selection.** CompleteBin, COMEBin, LorBin and
   SCGBinner all run clustering at several resolutions or graph densities and
   choose by marker quality. This is our D021/D022 shape: a pool scored by
   E045's selector.
2. **Marker cannot-links during clustering** (CompleteBin, REMAG, SCGBinner's
   loss). Contigs that share a single-copy marker should not merge.
3. **Marker-guided splitting** of contaminated bins (SemiBin2, TaxVAMB:
   k-means seeded by duplicated markers; CompleteBin: FLSpp). Our M2 already
   plans this.
4. **Fusion of partial bins** (QuickBin): merge smaller bins into larger,
   compatible ones. This targets dl_binner's measured failure, where genomes
   were split over 2–6 pure bins (E044).
5. **Short-contig recruitment after core binning** (QuickBin's residue,
   CompleteBin's ≥ 900 bp embedding). This is the lever the all-contigs
   universe rewards.
