# E047 — Tier 1 baselines on the dev suite

Status: done (2026-11-30) · Verdict: keep
Branch: none (harness code in `src/binbench`, no `src/binner` change) · Datasets: `cami2-oral` (route check), `cami2-gastrointestinal`, `cami2-skin`, `cami2-oral-mam-s6`, `cami2-gastrointestinal-mam-s0`, `cami2-skin-mam-s1`

## Question

What do SemiBin2, VAMB, MetaBAT2 and our floor recover on every dev dataset
(tier 1, D023)? These numbers anchor milestone 2. Its gate is "approaching
SemiBin2 on dev NC", and the MAM targets are its dev loop, but SemiBin2 has no
numbers there yet.

A question comes first. SemiBin2 without BAMs uses its documented
strobealign-aemb route (D024, SemiBin2 `docs/aemb.md`): depth on each contig's
two halves, at least 5 samples. Does that route give the same result as the
BAM run E046 validated (172 NC at ≥ 2 kb on multi-split Oral)? Only Oral has
BAMs, so Oral is where it can be checked.

## Plan

Written before any VM run (2026-11-29).

**Inputs** (`binbench prepare --split-depth`, `src/binbench/prepare.py`).
- *Split contigs:* each contig of a prepared dataset is cut into halves
  `<id>_1` and `<id>_2`. On the GI MAM target the output is byte-identical to
  SemiBin2 2.6.1's own `split_contigs` (136,834 halves).
- *Depth:* every sample's reads are mapped to the halves with strobealign 0.20
  `--aemb -R 6`, as SemiBin2's instructions say. This is done for each
  multi-split concatenation and each MAM target, and the result is stored as
  `split_depth/S<n>.tsv.gz` beside the dataset.
- *Read mirror:* reads must be downloaded again for this (step 5 kept only
  whole-contig depth). This time every MD5-checked read file is also copied to
  `binner/reads/<site>/` in our bucket. Later inputs then come from a fast VM
  job instead of hours of CAMI's 8 MB/s server. Examples are BAMs for COMEBin,
  depth variance, read-pair links between contigs, and new MAM targets. Cost:
  about $0.02/GB-month, so about $3/month for the dev sites' 155 GB and about
  $5/month with the test sites, paid by credits until 2027-01-12.

**Runs** (`binbench baseline`, the same settings as E046; SemiBin2 takes `-a`
split-contig depth instead of `-b` BAMs):

| Dataset | SemiBin2 | VAMB | MetaBAT2 | Floor |
| --- | --- | --- | --- | --- |
| `cami2-oral` | split depth (route check) | E046 | E046 | not run |
| `cami2-gastrointestinal`, `cami2-skin` | split depth | yes | yes | not run |
| three MAM targets | split depth, `single_easy_bin` | yes | yes | yes |

- *Floor* (`configs/baseline-hdbscan.yaml`): sklearn HDBSCAN on 146 features
  does not scale to the multi-split sites (100,000–300,000 contigs of at least
  1.5 kb). It runs on the MAM targets (5,000–38,000 contigs) only. Milestone 2's
  binner replaces it.
- *Diagnostic, Oral only:* MetaBAT2 with its documented depth input,
  `jgi_summarize_bam_contig_depths` from Oral's BAMs (mean and variance), is
  compared with our `--aemb` run (121 NC at ≥ 2 kb). The owner asked whether
  `--aemb` loses useful information such as variance. It is not part of the
  rule.

**Measured:** NC on all contigs and at ≥ 2 kb, NC genome–sample pairs, MQ,
bp-weighted purity, assigned fraction, wall time and peak memory, against each
dataset's ceiling (benchmarks.md: GI 265 / 240, Skin 595 / 497, MAM targets
87 / 76, 67 / 64, 90 / 81).

**Decision rule.**
1. *Route check (D024).* SemiBin2 from split depth on multi-split Oral is
   within ±5% of the BAM run in both universes: 163–181 NC at ≥ 2 kb (BAM 172)
   and 155–171 on all contigs (BAM 163).
   - *Pass:* SemiBin2's split-depth numbers are tier 1's SemiBin2 numbers
     everywhere.
   - *Fail:* SemiBin2's numbers on GI, Skin and the MAM targets are reported
     but marked unvalidated and not used as milestone 2's gate. The next step
     makes BAMs for them from the read mirror and reruns SemiBin2 from BAMs.
   - GI and Skin run in the same job as the check to save a day; if the check
     fails, about $4 of their SemiBin2 runs is wasted.
2. *Sanity of tier 1* (catches harness bugs; no keep or drop): every count is
   at most its ceiling. On each multi-split site SemiBin2 and VAMB beat
   MetaBAT2 at ≥ 2 kb, as on Oral. On each MAM target every tool beats the
   floor. A tool that breaks this pattern gets its log, inputs and per-sample
   counts checked before its numbers are accepted.

**Cost estimate** (credits):
- *Job A, split depth for Oral, Gastrointestinal and Skin:* n2-standard-16
  and a 150 GB disk. Downloads set the pace at about 110 minutes per site;
  `-R 6` mapping is unmeasured. About 6–7 hours, about $5–6 (10-hour cap, at
  most about $8).
- *Job C, the binners:* n2-standard-32. SemiBin2 on Oral, GI and Skin (about
  2–2.5 hours each, five samples at a time) with VAMB and MetaBAT2 alongside,
  then the MAM targets. About 6–8 hours, about $9–13 (10-hour cap).
- *Job B, the test sites' split depth* (Airways, Urogenital; nothing scored):
  about 4 hours, about $3.
- In all about $17–22, plus the read mirror's storage.

## Results

**Inputs (job A, `20261129t201648z-e047-split`, commit `455ce43`).**
- Ran on n2-standard-16 with a 150 GB pd-standard disk: 7 h 20 min, exit 0,
  about $6.2. Downloads set the pace again (Oral 164 min, GI 134, Skin 142).
- Produced 10 split-depth files for each of the six dev datasets (Oral
  5,928,514 halves, GI 1,040,838, Skin 2,432,222, MAM targets 77,638–212,968).
  Each sample maps about 5.0 Gbp to its site's halves. Sizes, sha256s and
  timings are in `split_depth.json`, and the cards name the files.
- Read mirror: 30 MD5-checked read files, 155 GB, in
  `binner/reads/<site>/`, each with a sha256 record.
- Checks:
  - every Oral file matches its recorded sha256;
  - each contig's mean depth over its halves matches its step 5 whole-contig
    depth (r 0.995–0.999 on log depth, median ratio 1.000);
  - SemiBin2 2.6.1's own `generate_cov_from_abundances` reads the gzipped
    Oral MAM files (7,027 contigs ≥ 1 kb, 10 columns).

**Binners (job C, `20261130t034539z-e047-tier1`, commit `1d9707a`,
n2-standard-32, 300 GB pd-balanced).**
- 8 h 13 min, exit 0 (all 11 tool runs 0), about $13. SemiBin2 on the three
  multi-split sites ran one after another (197, 148 and 146 minutes) and set
  the length. The other lanes ended after 3.5 hours.
- VAMB, MetaBAT2 and the floor on the MAM targets ran earlier on the Mac
  (4 threads).
- Scored on the Mac by `score.sh` (`binbench eval --tool-meta`). NC pairs, MQ,
  assigned fraction and purity are for all contigs, as in `binbench table`.

*Multi-split sites* (ceiling: all contigs / ≥ 2 kb):

| Site | Tool | NC | NC ≥ 2 kb | NC pairs | MQ | Assigned | Purity | Wall | Run |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Oral (758 / 516) | SemiBin2, split depth | 156 | 167 | 298 | 213 | 52.6% | 84.3% | 197 min | `20261130T070744Z-2ea7ca` |
| | SemiBin2, BAMs (E046) | 163 | 172 | 323 | 213 | 52.6% | 84.0% | 140 min | `20261129T165018Z-089711` |
| | VAMB (E046) | 146 | 181 | 305 | 191 | 50.3% | 78.6% | 77 min | `20261129T153917Z-faf99f` |
| | MetaBAT2 (E046) | 111 | 121 | 241 | 150 | 45.8% | 73.7% | 5 min | `20261129T142728Z-3bab50` |
| | MetaBAT2, jgi depth (diagnostic) | 94 | 98 | 186 | 135 | 44.5% | 66.8% | | `20261130T063532Z-2d46da` |
| Gastrointestinal (265 / 240) | SemiBin2 | 153 | 159 | 271 | 181 | 85.6% | 89.6% | 148 min | `20261130T120351Z-ddeff6` |
| | VAMB | 125 | 140 | 233 | 151 | 85.4% | 79.6% | 26 min | `20261130T041644Z-114207` |
| | MetaBAT2 | 111 | 114 | 200 | 149 | 82.4% | 80.4% | 7 min | `20261130T042405Z-30b16d` |
| Skin (595 / 497) | SemiBin2 | 142 | 165 | 214 | 249 | 71.0% | 80.9% | 146 min | `20261130T120413Z-0656dd` |
| | VAMB | 109 | 122 | 181 | 175 | 63.0% | 70.2% | 83 min | `20261130T054737Z-4361ea` |
| | MetaBAT2 | 88 | 93 | 145 | 152 | 60.5% | 62.1% | 25 min | `20261130T061137Z-7b58bd` |

*MAM targets:*

| Target | Tool | NC | NC ≥ 2 kb | MQ | Assigned | Purity | Wall | Run |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Oral s6 (87 / 76) | SemiBin2 | 52 | 53 | 57 | 93.3% | 90.1% | 63 min | `20261130T045239Z-85de10` |
| | MetaBAT2 | 43 | 43 | 50 | 88.5% | 81.4% | < 1 min | `20261129T201917Z-1e0889` |
| | VAMB | 30 | 30 | 32 | 90.7% | 64.1% | 44 min | `20261129T210325Z-2b19df` |
| | floor | 12 | 12 | 24 | 70.0% | 55.6% | | `20261129T201839Z-9bf2e9` |
| Gastrointestinal s0 (67 / 64) | SemiBin2 | 21 | 21 | 24 | 79.0% | 77.3% | 79 min | `20261130T061123Z-9fa30b` |
| | MetaBAT2 | 15 | 15 | 19 | 69.7% | 57.4% | 1 min | `20261129T210934Z-f93c8b` |
| | VAMB | 15 | 20 | 25 | 66.4% | 67.7% | 55 min | `20261129T220450Z-29c104` |
| | floor | 1 | 1 | 1 | 54.8% | 20.8% | | `20261129T210329Z-a5fab9` |
| Skin s1 (90 / 81) | SemiBin2 | 14 | 16 | 50 | 70.1% | 85.3% | 68 min | `20261130T071953Z-f5ba6f` |
| | VAMB | 13 | 23 | 30 | 45.2% | 77.9% | 79 min | `20261129T233628Z-070f11` |
| | MetaBAT2 | 10 | 10 | 32 | 60.4% | 69.7% | 2 min | `20261129T221720Z-5034ef` |
| | floor | 0 | 0 | 0 | 70.9% | 4.0% | | `20261129T220455Z-fa1421` |

- *SemiBin2 before reclustering* (NC all / ≥ 2 kb): Oral 110 / 120 (BAMs
  119 / 128), Gastrointestinal 93 / 102, Skin 62 / 84; MAM targets 35 / 35,
  19 / 19, 12 / 14. The runs are labelled `E047-semibin2*-prerecluster`.
- *Memory:* the harness records the largest single process (`ru_maxrss` of
  the children), not the sum of SemiBin2's five parallel trainings. SemiBin2
  peaks at 23.6–23.9 GB in every run whatever the dataset size (cause not
  checked), VAMB at 0.5–1.0 GB, MetaBAT2 at 0.4–5.2 GB. The VM as a whole
  peaked at about 52 GB of 125 GB.

**Against the decision rule.**
1. *Route check: pass.* On Oral, SemiBin2 from split depth gives 167 at ≥ 2 kb
   (window 163–181) and 156 on all contigs (155–171).
   - Every split-depth number on Oral is a little below the BAM run: −3% at
     ≥ 2 kb, −4% on all contigs, −8% in pairs, −6 to −8% before
     reclustering. MQ and purity are the same.
   - With one run each, the route cannot be told apart from run-to-run
     variation.
2. *Sanity: pass.*
   - Every count is below its ceiling.
   - At ≥ 2 kb, SemiBin2 and VAMB beat MetaBAT2 on Gastrointestinal (159 and
     140 against 114) and Skin (165 and 122 against 93).
   - On each MAM target every tool beats the floor.

**Against published numbers** (labelled as published; the protocols differ,
benchmarks.md):
- *SemiBin2:* Gastrointestinal 159 at ≥ 2 kb against TaxVAMB 2026's 160 HQ
  assemblies; 153 on all contigs against ≈ 140 (SemiBin2 2023). Skin 142 on
  all contigs against ≈ 130 (SemiBin2 2023) and ≈ 142 (GenomeFace 2024).
- *VAMB 5.0.4:* 140 (Gastrointestinal) and 122 (Skin) at ≥ 2 kb, against
  ≈ 100 and ≈ 97 for VAMB 3 (VAMB 2021). TaxVAMB's paper gives VAMB 5 198 on
  Oral; ours is 181.
- *MetaBAT2* is far above its published numbers again: 114 and 93 against
  ≈ 76–79 and ≈ 34–65. On Oral it reaches 121 from our `--aemb` depth but 98
  from `jgi_summarize_bam_contig_depths` (the depth the papers used), closer
  to the published 72. So part of the gap is the depth input. Why jgi depth
  does worse here is not checked; its 97% identity filter is one candidate.
- *Tool order:* SemiBin2 > VAMB > MetaBAT2 on Gastrointestinal and Skin, as
  in SemiBin2 2023 and GenomeFace 2024. On Oral VAMB leads at ≥ 2 kb, as in
  TaxVAMB 2026.

**What else the numbers show.**
- *The headroom is large.* On all contigs the best tool recovers 22% of
  Oral's ceiling, 58% of Gastrointestinal's and 24% of Skin's, and 60%, 31%
  and 16% of the three MAM targets'.
- *SemiBin2's marker-guided reclustering carries it.* On the multi-split
  sites it raises NC by 42–129% (Oral 110 → 156, Gastrointestinal 93 → 153,
  Skin 62 → 142), and purity from 54–65% to 81–90%. On the MAM targets it adds
  only 2–17 genomes.
- *VAMB bins only contigs ≥ 2 kb.* So its all-contigs count lags its ≥ 2 kb
  count most on the fragmented MAM targets (Skin s1: 13 against 23). At
  ≥ 2 kb it is the best tool on Skin s1 (23 against SemiBin2's 16), but on
  Oral s6 it is below MetaBAT2 in both universes (30 against 43).
- *The floor collapses into giant clusters.* sklearn HDBSCAN makes one
  cluster on Skin s1 (purity 4%) and 11 on Gastrointestinal s0 (purity 21%).
  It catches harness bugs and nothing more.
- *Depth variance did not help MetaBAT2* (the owner's question): jgi depth
  with variance gave 23 fewer NC at ≥ 2 kb on Oral than `--aemb` mean depth.

**Cost.** Job A about $6.2, job C about $13 and job B about $6: E047 cost
about $25 against the $17–22 estimate, mostly from slow downloads and serial
SemiBin2 runs. SemiBin2's sites ran one after another, so for 4.7 hours the
VM ran only one SemiBin2.
Two sites at once would likely fit in memory (the VM peaked at about 52 GB of
125 GB) and would probably have saved 2–3 hours (about $3–5).

**Job B, the test sites' split-contig depth** (`20261130t120552z-e047-split-test`,
commit `4ba8f6b`, n2-standard-16, 150 GB pd-standard). 7 h 24 min, exit 0,
about $6; nothing was scored and no truth was read.
- Airways took 239 minutes and Urogenital 205. CAMI's server gave 20–69
  minutes per sample, slower than for the dev sites.
- 10 split-depth files for Airways (8,297,768 halves) and 9 for Urogenital
  (914,866). Each matches its recorded size, and each sample maps about
  5.0 Gbp. The contig checksums match the cards, which now name the files.
- 19 more read files (98 GB) are mirrored; the mirror now holds all 49
  samples (254 GB).

## Verdict and next

**Keep.** The route check and the sanity checks pass, so tier 1 is done on
the dev suite. SemiBin2's split-depth numbers are tier 1's SemiBin2 numbers
everywhere.
- *M2's gate* (approaching SemiBin2 on dev NC) now has numbers. On all
  contigs: MAM targets 52, 21 and 14; multi-split Oral 156, Gastrointestinal
  153 and Skin 142.
- On Oral, SemiBin2 from BAMs (163 / 172) is the stronger SemiBin2 number. A
  claim to beat SemiBin2 on Oral must beat it too.
- *Next:* tier 2 (COMEBin on a GPU) and the one milestone run of tier 1 on
  the test sites, both before the credits expire; then M2.
