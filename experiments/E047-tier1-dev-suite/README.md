# E047 — Tier 1 baselines on the dev suite

Status: running (2026-11-29) · Verdict: pending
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
n2-standard-32, 300 GB pd-balanced).** Running.

## Verdict and next

Pending.
