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
- **Multi-split datasets** (card key `split_separator`): each genome is scored
  per sample, sized within that sample. `nc` and `mq` count distinct genomes
  recovered in any sample; `nc_genome_sample_pairs` and
  `mq_genome_sample_pairs` count genome–sample pairs, out of
  `genome_sample_pairs_total`. A genome counts in `nc_fragment_required` only
  if it is NC in a sample where its copy there has no contig above 90% of it.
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
universe and `protocol.secondary_min_contig_bp: 2000` the common floor.
`binbench run` and `binbench eval` score both and log them in one run record
(`metrics` and `metrics_secondary`); `binbench table` shows them as "NC" and
"NC ≥2kb".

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
2. **Common floor: contigs ≥ 2,000 bp** (`secondary_min_contig_bp: 2000`).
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

**Harness gap, fixed on 2026-11-28 before step 5.**
- *The problem:* `binbench` split bins by sample but kept global genome ids. A
  genome present in several samples got its size summed over all of them, so
  per-sample bins could never reach 90%.
- *The fix:* with a split separator, the harness itself makes per-sample genome
  ids (`S6|OTU_97.x`) from the contig prefix and sizes each within its sample
  (`Truth.by_sample`). NC counts distinct genomes, and genome–sample pairs are
  reported too. Prepared truth files keep CAMI's genome ids.
- No multi-split dataset had been scored, so no reported number changed.
  Rescoring E044's SemiBin2 bins gave the same 150 NC (184 at ≥ 2,500 bp).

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
  - Fewer genomes per run, so small differences are noise. Kim et al. 2026
    count a median of 179 reference genomes per Oral sample and 54 per
    Gastrointestinal sample (`benchmarks/Kim_2026_paper.md:46`). Only
    genomes that assembled reach the gold-standard assembly, though. Oral
    sample 6 has 89 (87 with ≥ 200 kb), the fewest of the 10 Oral samples
    (141–320), and perfect bins score 87 NC on it (run
    `20261128T165132Z-2eedcb`).
  - Published numbers are multi-split, so a MAM win must be confirmed on the
    multi-split dev sites before promotion.

## Datasets and roles

The cards in `datasets/` are authoritative. **The decision suite** (D044,
2026-12-11) is `cami2-gastrointestinal` and `cami2-oral` (design) and
`cami2-marine` (holdout). AGENTS.md's promotion rule ("wins NC on the dev
suite overall") reads it so; Skin is reported apart. **From D046 (2026-12-16)
it has a second tier of real assemblies:** `cami2-oral-megahit` (design) and
`cami2-marine-megahit` (holdout). The same reads assembled per sample by MEGAHIT
give three to four times fewer NC than the gold-standard contigs, and a mechanism
can win on one tier and do nothing on the other (E066). A config is promoted
only if it wins NC overall on both tiers and loses no large amount on any site.
**From D050 (2026-12-19) a third tier is a real cohort:** `prjna820119-megahit`, eight
real human-gut samples scored by CheckM2 (NC, MQ and Q; no truth, so no purity). A promotion
must also lose no NC there. The CAMI tiers keep guarding purity, which CheckM2 cannot see on
contigs without its marker genes, and a mechanism that selects with CheckM2-like gene content
is judged on the CAMI tiers only. On this tier SemiBin2 leads the default 265 to 221 NC and the
taxonomy mode gets 242 (E070).

| Dataset | Kind | Role | Note |
| --- | --- | --- | --- |
| `cami2-oral`: CAMI II toy human Oral, multi-split | simulated, 10 per-sample GSAs | dev (ready) | dl_binner's main dev site; GenomeFace trained on it; BAMs for COMEBin |
| `cami2-gastrointestinal`, multi-split | simulated, 10 per-sample GSAs | dev (ready) | low complexity (24–82 genomes per sample) |
| `cami2-skin`, multi-split | simulated, 10 per-sample GSAs | dev (ready; outside the decision suite from D044) | shares 313 of 610 genomes with Oral; confirms strain-related mechanisms on demand |
| `cami2-marine`: CAMI II marine, multi-split | simulated, 10 per-sample GSAs | dev (ready, E064; the suite's holdout, D044) | the first non-human site: 777 genomes and 200 circular elements, 18 million contigs (10.4 Gbp), half the bp under 1 kb; `sam` depth only; 2–7% species overlap with the human sites |
| `cami2-oral-megahit`: CAMI II Oral, per-sample MEGAHIT | simulated reads, own assemblies (10 samples), truth by alignment to the gold standard | dev (ready, E066; real-assembly tier, design) | 1.25 million contigs (1.40 Gbp); labelled bp 87.8%; `sam` and split depth; contigs carry about 1% errors below 10x (CAMI II's noisy reads) |
| `cami2-marine-megahit`: CAMI II marine, per-sample MEGAHIT | simulated reads, own assemblies (10 samples), truth by alignment | dev (ready, E066; real-assembly tier, holdout) | 4.57 million contigs (4.10 Gbp); labelled bp 91.4%; `sam` depth only |
| MAM targets `cami2-oral-mam-s6`, `cami2-gastrointestinal-mam-s0`, `cami2-skin-mam-s1` | simulated, 1 GSA + site depth | dev (ready, fast loop; on the Mac) | see above |
| `cami2-airways`, multi-split | simulated, 10 per-sample GSAs | **test** (sealed; opened once at E052, M2) | VAMB tuned hyperparameters on it (`vamb_paper.md:112`) |
| `cami2-urogenital`, multi-split | simulated, 9 per-sample GSAs | **test** (sealed; opened once at E052, M2) | VAMB tuned on it too |
| CAMI III toy human gut, subjects 2–10 | simulated reads, own assemblies | **test** (realism), later | untouched |
| CAMI III toy human gut, subject 1 | simulated, MEGAHIT | dev | dl_binner E009; assembly-limited |
| `dlbinner-oral-pooled` | pooled GSA, 10-sample depth | dev (ready) | the co-assembly protocol COMEBin used; heavily inspected |
| `prjna820119-megahit`: Han et al. 2025's Human gut II (PRJNA820119), eight of the paper's 30 samples (seeded), per-sample MEGAHIT | real reads (Illumina NovaSeq), no truth, CheckM2 1.1.0 | dev (ready, E070; the real-cohort tier, D050) | 1.76 million contigs (2.76 Gbp); `sam` and split depth; Metabuli + GTDB R226 labels; Han et al.'s assemblies are not shared, so their bins are context only |

VAMB's tuning on Airways and Urogenital may favour VAMB on our test sites; we
record that as a limitation and keep the split.

**Ceilings: perfect bins on each dataset** (every contig binned with its
true genome; runs labelled `step5-oracle`, `E052-oracle` for the test
sites, scored at the milestone, and `E064-oracle` for marine, run
`20261211T194915Z-469689`). No binner can score more under our protocol.
Marine's gap between the two universes (775 against 327) is the widest:
most of its genomes are fragmented into contigs under 2 kb.

| Dataset | Genomes | NC, all contigs | NC, ≥ 2 kb | NC genome–sample pairs |
| --- | ---: | ---: | ---: | ---: |
| `cami2-oral` | 799 | 758 | 516 | 1,690 |
| `cami2-gastrointestinal` | 268 | 265 | 240 | 536 |
| `cami2-skin` | 610 | 595 | 497 | 948 |
| `cami2-marine` | 976 | 775 | 327 | 4,657 |
| `cami2-oral-mam-s6` | 89 | 87 | 76 | — |
| `cami2-gastrointestinal-mam-s0` | 69 | 67 | 64 | — |
| `cami2-skin-mam-s1` | 90 | 90 | 81 | — |
| `cami2-airways` (test) | 828 | 794 | 370 | 1,581 |
| `cami2-urogenital` (test) | 254 | 249 | 224 | 431 |

- A genome misses NC under perfect binning only when its contigs in every
  sample sum to less than the 200 kb bin floor. In the ≥ 2 kb universe,
  fragmented genomes lose their short contigs and fall under the floor, so
  multi-split Oral's ceiling drops from 758 to 516, and Airways', the most
  fragmented site, from 794 to 370.
- The pair counts equal those counted directly from the truth files, which
  checks the per-sample scoring at full scale.

The data are at https://cami-challenge.org/datasets/toy-human-microbiome-project/
(archive `frl:6425518`). Each sample has `reads/anonymous_reads.fq.gz`,
`contigs/anonymous_gsa.fasta.gz` and `contigs/gsa_mapping.tsv.gz`. The CAMI III
*challenge* data have restricted terms and stay out of scope.

## Steps 5–6 workload and cost

**Measured in the step 4 pilot** (2026-11-28).
- *Jobs* `20261128t123429z-pilot2` and `20261128t125141z-pilot-ms`, with
  `timings.tsv` in the bucket under `binner/jobs/`.
- *Setup:* n2-standard-32, strobealign 0.20.0.
- *Sample:* Oral sample 6 (5.17 GB `fq.gz`, 16,657,576 read pairs).

| Step | Time |
| --- | ---: |
| Download one 1 GiB segment, one stream | 111 s (9.6 MB/s) |
| Download the whole sample, its 5 segments in parallel, MD5-checked | 374 s and 462 s (11–14 MB/s) |
| Download all 10 Oral assemblies in parallel (1.2 GB) | 93 s |
| Index: own assembly (189 Mbp) / 10-sample Oral concatenation (3.39 Gbp) | 1.6 s / 50 s |
| Map the whole sample with `--aemb`, 32 threads: to its own assembly / to the concatenation | 57 s / 162 s |
| Map the whole sample to the concatenation, SAM → BAM, 32 threads | 317 s (5.3 GB BAM) |
| 4-million-pair subsample to its own assembly, `--aemb`, 8 / 32 threads | 14.7 s / 14.3 s |
| Same subsample, SAM → BAM, 8 / 32 threads | 46.6 s / 32.2 s |

**What the pilot changed.**
- *Mapping is cheap.* It is about 15 times faster than dl_binner's E024
  (41–43 min per sample: strobealign 0.17, SAM output, 8 e2 vCPUs).
- *Downloading is the bottleneck.* Parallel streams on one file help only
  1.2–1.4×, so CAMI's server gives about 11–14 MB/s per client. All 49
  samples (about 253 GB) take about 5–6.5 hours to download. Whether
  downloading several samples at once beats that is untested; step 5 should
  try 2–3 at its start.
- *32 threads help some work.* `--aemb` against a small reference did not
  speed up from 8 to 32 threads; it is probably limited by reading one gzip
  stream. More cores help the large concatenations and SAM output.

**Step 5 estimate** (one n2-standard-32, about $1.55/hour; downloads overlap
mapping):

| Work | Hours |
| --- | ---: |
| Downloads: 49 samples' reads and all assemblies | about 5–6.5 (the wall-clock bound) |
| Multi-split mapping, `--aemb`, 49 samples | about 2.2 |
| BAMs for COMEBin, multi-split Oral, 10 samples | about 0.9 |
| MAM mapping, `--aemb`, 3 dev targets × 10 samples | about 0.5 |
| Index builds, truth, depth tables, checks | about 0.5 |
| **Step 5, wall-clock** | **about 6–8 (about $10–13)** |

**Running step 5.**
- *Machine:* n2-standard-32. Its 128 GB holds the 3.4 Gbp index, which was
  measured; a smaller VM would save a few dollars but its memory for the
  index is untested.
- *Disk:* 500 GB pd-balanced for the day, about $1.70.
- *Order:* the Oral MAM target first, then multi-split Oral (harness
  validation against TaxVAMB's Oral numbers), Gastrointestinal and Skin, then
  the test sites.
- *Bookkeeping:* process one site at a time, keep depth tables (and Oral's
  BAMs), then delete the reads.
- *Archive:* prepared inputs (assemblies, truth, depth), not reads. Oral's
  BAMs (45 GB, about $0.90/month) stay in the bucket while COMEBin may still
  run (D027); since D025 they can be remade from the read mirror.

**Measured in step 5, Oral** (job `20261128t145426z-prep-oral`, commit
`927d8d0`; per-step timings in each dataset's `prepare.json`).
- *Whole site:* 107 minutes on n2-standard-32, about $3, for 10 samples'
  reads (51.7 GB), the concatenation, the MAM target and 10 BAMs.
- *Downloads:* three samples at once, two streams each, averaged 8.7 MB/s in
  all; each sample took 22–39 minutes. Several samples at once gave no more
  than one sample's segments in parallel did in the pilot (11–14 MB/s), so
  CAMI's server caps each client.
- *Mapping per sample, 32 threads:* `--aemb` to the concatenation 106–143 s;
  sorted BAM 245–328 s (about 4.6 GB each); `--aemb` to the MAM target
  53–55 s. strobealign needs about 15 GB of memory for the 3.39 Gbp
  concatenation. Mapping kept up with downloads.
- *Mapping rates:* 99.9% of every sample's bases map to the concatenation.
  To the sample-6 MAM target, sample 6 maps 99.9% and the others 56–96%.
- *Other sites:* without BAMs a sample maps in about 3 minutes, less than its
  download, so they ran on n2-standard-16 (64 GB, about $0.85/hour with the
  disk) at half the price.

**Measured in step 5, the other four sites** (job
`20261128t164839z-prep-rest`, n2-standard-16, two samples at once).
- *Whole job:* 7 hours 31 minutes, about $6.4. Each site took 110–116
  minutes, set by downloads at 7.2–8.0 MB/s.
- *Mapping per sample, 16 vCPUs:* `--aemb` to the concatenation 76–115 s
  (Urogenital, 1.2 Gbp) up to 198–302 s (Airways, 3.5 Gbp and 4.1 million
  contigs); to a MAM target 70–77 s. Mapping never held up the downloads.
- *Mapping rates:* 99.9% or more of every sample's bases map to its site's
  concatenation. To the MAM targets, the other samples map 50–90%
  (Gastrointestinal sample 0) and 69–99% (Skin sample 1).

**Step 5 in total:** about 9 VM-hours and about $9 for 49 samples (253 GB of
reads), inside the $10–13 estimate. It took longer than planned only because
CAMI served about 8 MB/s instead of the pilot's 11–14.

**Measured in step 6, multi-split Oral** (E046, job
`20261129t141718z-e046-cpu`, n2-standard-32, 2 h 27 min, about $3.9).
- *SemiBin2* (2.3 h, peak 23.6 GB): coverage and features took 17 minutes.
  Training took 45–54 minutes per sample, five samples at a time with 3
  threads each, and binning 5–9 minutes per sample. One `multi_easy_bin` on 32
  threads trained at 187 s per epoch, about 47 minutes per sample one after
  another, so per-sample steps in parallel are the way to run it on CPU.
- *VAMB* (4 threads alongside): 77 minutes, 1.0 GB. *MetaBAT2:* 4.6 minutes,
  5.2 GB.
- *Neither trainer uses more threads:* SemiBin2's data loader and VAMB's
  epochs are bound by single-threaded Python (Mac measurements in E046).
- *COMEBin* needs a GPU: on CPU an estimated 15–30 hours. No T4 was free in
  us-central1-a on 2026-11-29, and on 2026-12-02 only a Spot T4, preempted
  within minutes (E048).
- *Tier 1 elsewhere:* Gastrointestinal and Skin should take about as long as
  Oral. Each MAM target trains one SemiBin2 model, about an hour.

**Measured in step 6, split-contig depth for SemiBin2** (E047 job
`20261129t201648z-e047-split`, commit `455ce43`, n2-standard-16, 150 GB
pd-standard, 7 h 20 min, about $6.2; per-sample timings in each dataset's
`split_depth.json`).
- *Per site:* Oral 164 minutes, Gastrointestinal 134, Skin 142, set by
  downloads again (15–44 minutes per sample, two samples at once).
- *Mapping per sample* (`--aemb -R 6` to the halves, 16 threads): 6–10
  minutes on Oral's 5.9 million halves, 2–12 on Gastrointestinal's 1.0
  million, 5–13 on Skin's 2.4 million; 1–5 minutes to a MAM target's halves.
- *Read mirror:* 155 GB for 30 samples, about one minute per sample to copy
  into the bucket.
- *Check on Oral:* each contig's mean depth over its two halves matches its
  whole-contig depth from step 5 (correlation 0.995–0.999 on log depth,
  median ratio 1.000). SemiBin2 2.6.1's own reader loads the gzipped files.
- *Test sites* (job `20261130t120552z-e047-split-test`, same setup, 7 h 24
  min, about $6; nothing scored): Airways 239 minutes, Urogenital 205.
  CAMI's server was slower than ever, 20–69 minutes per sample (1.3–4.4 MB/s
  each, two at once). Mapping took 9–13 minutes per sample to Airways' 8.3
  million halves and 2–3 to Urogenital's 0.9 million. The mirror grew by
  98 GB to 254 GB.

**Measured in step 6, tier 1 on the dev suite** (E047 job
`20261130t034539z-e047-tier1`, commit `1d9707a`, n2-standard-32, 300 GB
pd-balanced, 8 h 13 min, about $13).
- *SemiBin2 from split-contig depth, 32 threads, five samples at a time:*
  Oral 197 minutes (features about 28 of them, against 17 from BAMs),
  Gastrointestinal 148, Skin 146; each MAM target 63–79 minutes on 6 threads.
- *VAMB* 26 minutes (Gastrointestinal) and 83 (Skin) on 4 threads; *MetaBAT2*
  7 and 25 minutes. On the Mac, VAMB took 44–79 minutes per MAM target and
  MetaBAT2 1–2.
- *Memory:* SemiBin2's largest process peaks at about 24 GB in every run; the
  VM peaked at about 52 GB of 125 GB.
- *Scheduling:* SemiBin2's three sites ran one after another and set the
  length; the other lanes ended after 3.5 hours. Run two SemiBin2 sites at
  once next time, which would probably save 2–3 hours.

**What this means in time.**
- Steps 5 and 6 together are about 1–2 days of unattended VM time and roughly
  $30–50 of credits, well within the credits, which expire 2027-01-12.
- It does not block development. Jobs run on the VM while work continues on
  the Mac, and the Oral MAM target is ready within the first hours of step 5.
- Every large job is estimated against the remaining credits first, and the
  owner is asked when in doubt, because spending past the credits is real
  money.

## Published numbers

Labelled as published. Our own numbers are at the end of this section and in `binbench table`.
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
- TaxVAMB's preprint (bioRxiv 2024, doi 10.1101/2024.10.25.620172, v1 text,
  read for E052) gives other HQ-assembly counts: TaxVAMB 272 against the next
  best binner's 138 (VAMB) on Airways, 158 against 127 (AVAMB) on
  Urogenital, 178 against 163 (SemiBin2) on Gastrointestinal, 272 against
  184 (COMEBin) on Skin and 274 against 195 (VAMB) on Oral. Taxonomy gives
  its largest gain on Airways in both versions.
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
- *Result (E046, 2026-11-29, D024):* SemiBin2 172 and VAMB 181 pass, and
  MetaBAT2 is the lowest with 121, although that is 68% above its published
  72.
- *COMEBin (E048, 2026-12-02, D027):* not run. The GPU set-up worked, but the
  Spot T4 was preempted and no on-demand T4 was free in us-central1-a for 3
  hours. The validation stands on two tools; COMEBin's 206 is used as a
  published reference.

**Tier 1 on the dev suite** (E047, 2026-11-30; NC on all contigs / at ≥ 2 kb,
distinct genomes; run ids in the E047 note). SemiBin2 uses split-contig depth
everywhere (D024); on Oral its BAM run gives 163 / 172.

| Dataset | Ceiling | SemiBin2 | VAMB | MetaBAT2 | Floor |
| --- | ---: | ---: | ---: | ---: | ---: |
| Oral, multi-split | 758 / 516 | 156 / 167 | 146 / 181 | 111 / 121 | |
| Gastrointestinal, multi-split | 265 / 240 | 153 / 159 | 125 / 140 | 111 / 114 | |
| Skin, multi-split | 595 / 497 | 142 / 165 | 109 / 122 | 88 / 93 | |
| Oral s6, MAM | 87 / 76 | 52 / 53 | 30 / 30 | 43 / 43 | 12 / 12 |
| Gastrointestinal s0, MAM | 67 / 64 | 21 / 21 | 15 / 20 | 15 / 15 | 1 / 1 |
| Skin s1, MAM | 90 / 81 | 14 / 16 | 13 / 23 | 10 / 10 | 0 / 0 |

- Against published numbers: SemiBin2 on Gastrointestinal 159 at ≥ 2 kb
  against TaxVAMB 2026's 160. MetaBAT2 is far above every published number,
  partly from our depth input (E047).

**Our binner on the dev suite** (same protocol; run ids in the E051 and E053
notes). v0 with `configs/default.yaml` since D032 (E053: tolerant long-contig
groups), and with D030's default (E051) before it:

| Dataset | v0 (D032) | v0 (D030) | SemiBin2 |
| --- | ---: | ---: | ---: |
| Oral, multi-split | 202 / 234 | 196 / 228 | 156 / 167 |
| Gastrointestinal, multi-split | 168 / 177 | 161 / 171 | 153 / 159 |
| Skin, multi-split | 194 / 220 | 186 / 212 | 142 / 165 |
| Oral s6, MAM | 57 / 58 | 57 / 58 | 52 / 53 |
| Gastrointestinal s0, MAM | 29 / 38 | 28 / 37 | 21 / 21 |
| Skin s1, MAM | 28 / 36 | 28 / 36 | 14 / 16 |

**The decision suite and the default since D043** (multi-split, `sam` depth
(D039), NC on all contigs / at ≥ 2 kb; run ids in the E063, E064 and E065
notes). D045 adds the pooled pass over cross-sample pieces:

| Dataset | Ceiling | v0 (D045) | v0 (D043) | SemiBin2 |
| --- | ---: | ---: | ---: | ---: |
| Gastrointestinal (design) | 265 / 240 | 190 / 196 | 188 / 196 | 153 / 159 |
| Oral (design) | 758 / 516 | 253 / 269 | 244 / 264 | 156 / 167 |
| Marine (holdout) | 775 / 327 | 299 / 254 | 163 / 199 | 122 / 139 |
| **The suite** | 1,798 / 1,083 | **742 / 719** | 595 / 659 | 431 / 465 |
| Skin (outside the suite) | 595 / 497 | 219 / 236 | 217 / 234 | 142 / 165 |

- *Real genomes.* AMBER's rule sizes a genome by its assembled bp, so a
  genome at 1x coverage is a full target. D045's suite count holds 627
  genomes with one recovered copy that is 90% sequenced (D043: 595), and 730
  that are whole across their recovered copies.
- *Marine's gain is a best case:* gold-standard contigs have no errors, and
  the pass links contigs by exact overlaps (E065). Real assemblies are
  E066.

**Milestone runs on the sealed test sites.** M2's first (E052, 2026-12-04,
commit `8a9e91f`): v0 with `configs/default.yaml` (D030) and tier 1, same
protocol and settings as on dev, each scoring a logged milestone access.
NC on all contigs / at ≥ 2 kb, distinct genomes; run ids in the E052 note.

| Dataset | Ceiling | v0 | SemiBin2 | VAMB | MetaBAT2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Airways, multi-split | 794 / 370 | 125 / 163 | 103 / 111 | 81 / 107 | 60 / 65 |
| Urogenital, multi-split | 249 / 224 | 125 / 136 | 113 / 117 | 102 / 111 | 96 / 102 |
| Sum | 1,043 / 594 | 250 / 299 | 216 / 228 | 183 / 218 | 156 / 167 |

- *v0 against SemiBin2:* 116% on all contigs (dev 120%), 131% at ≥ 2 kb
  (dev 124%). Fragment-required 147 against 136, genome–sample pairs 473
  against 333, purity 96% against 81–92%. NC from multi-contig bins is
  level (156 against 154; dev 112%).
- *Against published numbers:*
  - Our SemiBin2 is 105–107% of SemiBin2 2023's counts (all contigs).
  - Our SemiBin2 and VAMB are 90–91% of TaxVAMB 2026's on Urogenital
    (≥ 2 kb).
  - v0's ratio to SemiBin2 equals GenomeFace's in its paper (1.21 and
    1.11 against 1.20 and 1.11).
  - TaxVAMB 2026's 238 on Airways at ≥ 2 kb is well above v0's 163; on
    Urogenital v0's ratio to SemiBin2 (1.16) lies inside TaxVAMB's
    (1.11–1.20).
- *Runtime on n2-standard-32:* v0 29 and 8 minutes alone; SemiBin2 163 and
  125 minutes sharing the machine.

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
     milestone. The floor runs on the MAM targets only: sklearn HDBSCAN on
     146 features does not scale to 100,000–300,000 contigs (E047).
   - *Why these:* two different strong architectures that run on CPU (a
     contrastive model with marker re-clustering, and a VAE with medoid
     clustering), plus a floor that runs in minutes.
2. **Tier 2, mainly multi-split Oral:** the two strongest published tools there.
   - *COMEBin:* the best without taxonomy, 206 HQ assemblies. Planned on Oral
     with contigs ≥ 2 kb (the pre-filter TaxVAMB's benchmark applied to every
     binner; D026 dropped the MAM targets). Deferred: no T4 held long enough
     (E048, D027), so its published 206 is the reference.
   - *TaxVAMB:* the best overall, 251. It is included only if its taxonomy
     step (an MMseqs2 or Metabuli database of 100 GB or more) fits the disk
     and time.
   - *Other sites:* only if a claim needs that site's best tool.
3. **Tier 3, optional:**
   - *CompleteBin:* the test case for the all-contigs universe, because it
     bins contigs down to 900 bp. It joins only if a CPU pilot on one MAM
     target finishes within about 8 VM-hours (its README: "training can run
     on CPU, but a CUDA GPU is recommended"). Headline numbers only at its
     published settings; a run with fewer epochs or other changes is
     labelled as modified (D025).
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
