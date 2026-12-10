# E062 — Complete v0's bins with unbinned and short contigs (recruitment)

Status: done (2026-12-10) · Verdict: keep (D041): S4, then fusion, then the likelihood recruiter; +29 NC (603 → 632), confirmed end to end; the default
Branch: `exp/E062-recruitment`, merged · Datasets: `cami2-gastrointestinal`, `cami2-oral`, `cami2-skin` (multi-split, dev)

## Question

Can a truth-free recruiter add v0's unbinned contigs, from 500 bp up, to
its finished bins precisely enough to gain NC genomes under the `sam`
working depth (603 NC)?

Why now (D038, D040; plan.md target 6):
- **It is the largest measured headroom.** On D037's runs, perfect
  recruitment of unbinned contigs gave +69 NC from contigs ≥ 1 kb and
  +100 from 500 bp (E059). Under `sam`, 352 reachable genomes are missed,
  and short-contig is the largest class (137; E061).
- **The old recruiter failed on strains.** E059's nearest-centre recruiter
  placed only 9–42% of its bp correctly, mostly into strains' bins or for
  genomes without a bin. `sam` has since lowered strain neighbours on Oral
  (E060), D038's first condition for revisiting.
- **D038's second condition** for deep learning is "a recruitment step
  needs a learned classifier". This experiment tests one beside the
  likelihood recruiter.

## Research (2026-12-09)

- **CompleteBin v4** (bioRxiv, posted 2026-10-21; read in full from
  `agent_context/papers/bin_tools/completebin_paper.md`; code read at
  v1.2.3.6, the same date). It has **no recruitment step**. It embeds and
  clusters every contig ≥ 850 bp (training may go down to 768 bp to fill
  batches), with three Leiden-and-Galah rounds and a final k-means on the
  residue. Its v4 tokens are the whole-contig TNF plus **5** patch TNFs
  (not 16). Corrections to the brief:
  - *v4 has an ablation* (three CAMI II marine gold-standard samples,
    Supplementary Note 6). Removing any one of the three representation
    pieces lowers mean F1 from 0.514 to 0.492–0.493. Fixed views instead
    of dynamic ones cost 38 MQ genomes, and dropping the pretraining cost 11
    NC. Replacing its ensemble clustering with one Leiden result cost 17
    NC and 40 MQ, about as much as any one representation piece.
  - *On human CAMI II it is level.* Its gains are on marine and plant
    (+7–23% NC) and real environmental data. On the assembled human sites
    the paper reports "comparable performance" against the second-best
    tool.
  - *The CAMI pretraining is filtered.* For CAMI II it used separate
    weights trained on 15,268 proGenomes v3 species, after removing every
    genome ≥ 95% ANI to a CAMI II reference. It still learns genus-level
    taxonomy from references, so it is reference-assisted here (D033).
  - Its bin polishing removes contigs far from a bin's centroid. Removals
    must pass a length-stratified permutation test on coverage vectors and
    are capped at 20–25% of the bin's bp.
- **QuickBin** (Commun Biol 2026; `QuickBin_paper.md`, phase 6,
  "residue"). It clusters contigs ≥ 2.5 kb, then compares each shorter
  contig (from 200 bp) only to existing bins. Each contig joins its best
  bin if a small network trained on synthetic metagenomes passes it.
  Cutoffs tighten as contigs get shorter, "so most are not added".
- **Probabilistic precedents.**
  - MaxBin assigns contigs by EM, with Poisson coverage times an empirical
    TNF-distance probability.
  - MetaBAT turns TNF distance into a probability by contig length, using
    tables learned from reference genomes.
  - MetaBAT-LR (PeerJ 2023) trains a random forest on a subset of its own
    initial bins to recruit unbinned contigs. It is the closest published
    pseudo-label classifier, and it uses Hi-C links.
- **Searches for 2026 tools** found no newer recruiter beyond QuickBin and
  CompleteBin. A 2026 Nature Communications benchmark of binning tools
  could not be read (login redirect).

What this means for E062:
- No published tool recruits with a calibrated "none of the bins" option.
  QuickBin's is a threshold, and CompleteBin has none. The error that sank
  E059's recruiter is contigs from genomes without a bin.
- CompleteBin's short-contig gain comes from embedding and clustering
  ≥ 850 bp contigs together, with a reference-pretrained model, on
  environmental data. On human CAMI II it was level, and E059 found no
  learned metric of TNF and depth better than raw features. A learned arm
  here must be a classifier of v0's own bins, not a new embedding.

## Plan

Written before any E062 run (2026-12-09). Offline, on the Mac, on the
logged `sam` runs (GI `20261208T160347Z-6e755e`, Oral
`20261208T220303Z-915f6f`, Skin `20261209T031447Z-1bf778`). A recruiter
only adds contigs of a sample to that sample's selected bins (≥ 200 kb);
it never moves or removes a binned contig. Truth is used only in this
folder, to diagnose and to score.

### Step 1: inputs

- 4-mer counts of every contig from 500 bp (a Rust tool, checked equal to
  `binner.features.kmer_counts` on sampled contigs); the `sam` depth
  table covers every contig.
- Each run's bins, pool and marker table, through E061's `common.py`.

### Step 2: diagnosis (truth)

1. **The ceiling under `sam`.** Perfect recruitment (each unbinned contig
   of a genome copy joins that copy's largest bin), from ≥ 1 kb, from
   500–999 bp and from 500 bp, scored by the harness. How many bins cross
   90% completeness, and how much bp they need.
2. **E059's distance recruiter under `sam`** (thresholds 1.0, 1.5, 2.0):
   NC, purity and the precision of recruited bp.
3. **Where wrong recruits go.** Each wrongly recruited bp is one of:
   - another genome of the same species (a strain), of the same genus, or
     more distant;
   - each split by whether that genome has its own bin in the sample;
   - or a contig with no genome in truth.
4. **What could separate them.** For contigs whose copy has a bin, the
   share whose own bin ranks first, by depth alone, composition alone and
   both, per length band. Also the share of their bp found inside a binned
   contig of another sample's assembly (exact 31-mers; see R3).

### Step 3: recruiters (truth-free; truth only scores)

- **R0, distance:** E059's recruiter, as the baseline.
- **R1, likelihood.** Each selected bin is a genome model, and the
  sample's other genomes are explicit competitors.
  - *Depth:* a contig's log depth in each column is its bin's
    bp-weighted mean, plus a shared contig offset, plus noise. The noise
    variance is a floor plus a counting term that grows as expected reads
    (depth × length / 150) fall. Variances and the offset's spread are fit
    on the bins' own members by robust regression on length (truth-free).
  - *Composition:* the bin's 4-mer frequencies as a multinomial, with a
    temperature for overlapping k-mers, chosen on the design sites.
  - *Competitors:* every selected bin of the sample, plus background
    components: the pool's non-selected candidates (≥ 50 kb) that share
    under 10% of their bp with selected bins, taken greedily by size
    without overlap. These stand for genomes v0 saw but did not select:
    strains, mixtures and fragments.
  - *Decision:* a contig joins bin B only if B explains it best of all
    components, beats the runner-up by a margin m(length), and is typical
    of B (its score is above B's own members' α-quantile at that length).
    A contig carrying a marker family B already has is refused (a
    cannot-link).
  - *Calibrated rejection, leave one bin out.* Remove bin B from the
    competitors and score B's members and simulated fragments of them
    (500–2,500 bp, composition from the sequence, depth noise from the
    fitted model). Whatever another bin accepts is a false accept from a
    "genome without a bin". m(length) is set per site so that the false
    accept rate is at most α. This uses no truth: v0's own bins stand in
    for genomes.
- **R2, learned (the deep-learning arm).** Per sample, a small network
  classifies a contig into one of the same components. Inputs: 4- and
  5-mer frequencies, log depth and log length.
  - *Training:* on v0's own bins (pseudo-labels), from members plus
    dynamic sub-fragments (500–2,500 bp, regenerated every epoch, as
    CompleteBin's views), with the same depth noise model.
  - *Rejection:* the maximum class probability, calibrated as in R1. Five
    models, each trained without a fifth of the bins, measure the false
    accept rate on the bins they did not see.

  It asks whether a learned decision beats the generative one on the
  same evidence. It runs in the `ml` environment.
- **R3, cross-assembly anchors.** On multi-split data each sample has its
  own assembly. A contig that is short in sample s is often inside a long
  contig of another sample's assembly, where the genome assembled better.
  - *Evidence:* FracMinHash 31-mer containment (a Rust tool) of each
    unbinned contig in binned contigs of other samples. Those contigs'
    bins are linked to bins of sample s by shared 31-mers between bins.
  - *Use:* a contig joins only a bin it is anchored to, and only if the
    depth model also prefers it (R1's test restricted to anchored bins).

  This is new evidence from outside the features that built the clusters
  (E061's lesson). It needs no reference.
- Combinations of the arms that win alone.

**Operating points** (α, the temperature, the arms' combination and the
depth columns used) are chosen on GI and Oral only. Skin is the holdout,
scored once for each frozen arm, as in E061.

**Added during the design phase (2026-12-09), before any Skin score of a
new arm.**
- *F, fusion.* `diag_r1.py` found most recruitable bp ≥ 5 kb inside
  background components of the bin's own genome. They are split-off pieces
  of the genome, so merging a whole component is a fourth arm. Its rule
  (`fuse`) and thresholds were chosen on GI and Oral.
- *The depth model became negative binomial.* The first, log-normal
  version broke at expected read counts below 1.
- *Calibration of bands below 1 kb* uses simulated fragments (`fragments.py`)
  instead of borrowing the 1–1.5 kb margin.

**Frozen on GI and Oral (2026-12-10), before Skin.** These are the `src`
defaults:
- fusion with no shared marker family (`d0`), plain-depth shape ≤ 0.5 and
  JSD ≤ 0.002;
- then R1 with all 20 depth columns, τ = 0.25, α = 0.02 and α_t = 0.01,
  from 500 bp.

Why this setting:
- On the design sites it gives GI 180 and Oral 235: +15, with purity down
  0.002 and 0.003.
- α = 0.05, or the looser `d1das` marker rule, adds at most one NC per
  site and costs Oral 0.006–0.007 purity.
- τ = 1 ties it, and τ = 0 loses 4 on Oral.

**The learned arm, frozen on GI and Oral (2026-12-10), before Skin.**
- *R2 at α = 0.05,* after the same fusion (F+R2). It is the only α at which
  R2 gains on both design sites inside the purity guard.
- *At α ≤ 0.02 it accepts nothing on Oral.* The network is overconfident
  on bins it never saw, so held-out bins already exceed those false-accept
  rates.
- *α = 0.1 fails Oral's purity guard* (−0.0053).
- *The comparison with R1 is F+R1 (frozen) against F+R2 (frozen),* by the
  rule above.

### Step 4: `src` and end to end (only if an arm keeps offline)

- The winning recruiter goes into `src/binner` as a step after selection.
  - *Config keys,* off by default: `recruit` and
    `recruit_min_contig_length`.
  - *Contigs below the floor:* v0 reads their sequences and depth only
    for recruitment.
- E061's S4 tie-break comes with it if the two combine (D040).
- Logged runs on all three dev sites, on the Mac, or as one Spot VM job
  with a cost estimate first (about $2 at E061's runtimes). They must
  reproduce the offline numbers.

### Decision rule (pre-registered)

Against the `sam` runs (603 NC: GI 175, Oral 225, Skin 203), with the
harness's NC on all contigs:
- **Keep:** the chosen recruiter gains **≥ 12 NC** over the three sites,
  with gains on at least two sites and no site losing more than 3. Every
  site's bp-weighted purity must fall by **at most 0.005**. This is
  E061's bar, 2% of 603.
- **Change:** a gain of 1–11, or ≥ 12 that fails one of the other
  conditions.
- **Drop:** no gain.
- **Learned arm.** R2 replaces a non-learned winner only if it gains at
  least **5 NC more** over the three sites, with no site worse by more
  than 2. It would bring PyTorch into `src/binner`, which D038 kept out,
  and would need its own decision.
- **S4 bundle.** S4 joins if the recruiter plus S4 beats the recruiter
  alone over the three sites, with no site losing.

Secondary metrics (reported, not decisive): NC at ≥ 2 kb, MQ, assigned
fraction, recruited bp and their precision, and runtime.

**Cost:** offline work needs no cloud. An end-to-end VM job, if needed,
costs about $2 and is estimated here first.

## Results

All offline, on the Mac. Truth was used only in this folder. Tools:
- `seqtools/` is a Rust tool with three commands:
  - 4- and 5-mer counts from 500 bp (equal to `binner.features.kmer_counts`
    on 1,000 sampled contigs of GI and of Oral);
  - fragment counts;
  - FracMinHash anchors.
- `common.py` loads a run's contigs from 500 bp with their depth, bins and
  truth, and `ceiling.py` measures the ceiling.
- `recruit.py` holds the truth-free R0 and R1 and the fusion rule.
- `arms.py` scores the arms, `r2.py` is the learned arm and `anchors.py`
  is R3.
- `diag_r1.py`, `fusion_diag.py`, `fusion_pairs.py` and `gap.py` hold the
  diagnoses.
- `final.py` runs the `src` module itself (`binner.recruit`) on a logged
  run, as the pipeline calls it. `s4_bins.py` replays E061's S4.

### Step 2: the ceiling under `sam`, and where E059's recruiter fails

Perfect recruitment into each genome copy's largest bin (`ceiling.py`,
scored by the harness):

| Recruited | GI | Oral | Skin | Three sites |
| --- | ---: | ---: | ---: | ---: |
| none (the `sam` runs) | 175 | 225 | 203 | 603 |
| contigs of 500–999 bp | 182 | 243 | 215 | 640 |
| unbinned contigs ≥ 1 kb | 191 | 252 | 234 | 677 |
| unbinned contigs ≥ 500 bp | 198 | 271 | 242 | **711** |

**The hard part is the background.** Unbinned bp from 500 bp, by whether
the contig's genome copy has a bin in its sample:

| | GI | Oral | Skin |
| --- | ---: | ---: | ---: |
| the copy has a bin (recruitable) | 89 Mb | 135 Mb | 109 Mb |
| the copy has no bin (must be refused) | 169 Mb | 999 Mb | 636 Mb |

So a recruiter must refuse at least 2 (GI) to 7 (Oral) contigs for every
one it takes.

**E059's distance recruiter (R0) under `sam`** (from 500 bp; thresholds as
E059; `arms-r0-*.json`):

| Threshold | GI NC (purity) | Oral NC (purity) | Skin NC (purity) | precision of bp |
| --- | --- | --- | --- | --- |
| base | 175 (0.9825) | 225 (0.9588) | 203 (0.9617) | |
| 1.0 | 175 (0.9816) | 229 (0.9423) | 206 (0.9305) | 0.78, 0.32, 0.23 |
| 1.5 | 180 (0.9772) | 226 (0.8623) | 213 (0.8844) | 0.64, 0.19, 0.18 |

`sam` raised GI's precision (0.15–0.42 on D037's runs), but on Oral and
Skin R0 fails the purity guard at every threshold. **Its wrong recruits are
strains of genomes without a bin.** At threshold 1.0, against 15 Mb correct
on each site:

| | Oral | Skin |
| --- | ---: | ---: |
| another strain, whose genome has no bin | 18.9 Mb | 26.0 Mb |
| another strain, whose genome has a bin | 7.1 Mb | 3.5 Mb |
| same genus, no bin | 4.7 Mb | 15.0 Mb |

The distance has no "none of these bins" option.

**What separates them** (`diag_r1.py` and side scripts):
- *Short contigs' depth fits their genome's bin.* Contigs of 500–999 bp
  whose copy has a bin deviate from it by 0.07–0.16 in log depth (median
  absolute deviation), close to the bin's own members (0.06–0.14).
- *Unbinned contigs ≥ 1 kb of a binned genome often do not.* Their
  per-assembly EM columns are off by 0.3–2 in log depth, and their plain
  columns less so. That is sequence shared with a strain in another
  assembly, whose reads the EM splits differently.
- *Most of the recruitable bp ≥ 5 kb sit inside background components of
  their own genome.* On GI that is 46 of 63 Mb: the genome was split
  between the selected bin and another pool candidate. Merging every such
  component into its genome's bin (perfect fusion) gives GI 187 (+12;
  `fusion_diag.py`).
- *Cross-assembly anchors (R3) cannot tell strains apart.* At anchor score
  ≥ 0.5, Oral's recruitable short contigs are anchored to their own bin
  for 41 of 50 Mb. But 217 Mb of short contigs from genomes without a bin
  are anchored to some bin too, because strains share their sequence
  across assemblies. GI looks the same (14 Mb of 500–750 bp contigs
  anchored wrongly, against 6 Mb right). Anchors can only filter depth
  evidence, not replace it; R3 was not taken further.

### Step 3: the recruiters on the design sites (GI, Oral)

R1 (the likelihood recruiter), F (fusion) and R2 (the learned arm), alone
and combined. NC, with purity in brackets; base 175 (0.9825) and 225
(0.9588):

| Arm | GI | Oral |
| --- | --- | --- |
| R1 alone, α = 0.02 | 175 (0.9825) | 230 (0.9571) |
| R1 alone, α = 0.05 | 177 (0.9821) | 230 (0.9531) |
| R2 alone, α = 0.05 | 177 (0.9823) | 233 (0.9561) |
| F alone (`d0`) | 180 (0.9803) | 231 (0.9572) |
| F alone (`d1das`) | 182 (0.9798) | 231 (0.9543) |
| **F + R1, frozen** (`d0`, τ 0.25, α 0.02) | **180 (0.9802)** | **235 (0.9556)** |
| F + R1, α = 0.05 | 181 (0.9798) | 236 (0.9516) |
| F (`d1das`) + R1, α = 0.02 | 182 (0.9797) | 236 (0.9528) |

- *R1's errors are still strains without a bin,* but about seven times fewer. At
  α = 0.02 on Oral it recruits 34 Mb with 87% of the bp correct; 2.8 Mb of
  the rest are strains of genomes without a bin.
- *R2 equals R1 on GI and beats it on Oral.* At similar bp, R2's precision
  is higher (45 Mb at 0.85, against R1's 51 Mb at 0.76). Its calibration
  accepts nothing at α ≤ 0.02.
- *Fusion's errors are impure components.* `d0` (no shared marker family)
  keeps purity best. `d1das` adds 2 NC on GI but costs Oral 0.003 more
  purity.
- *What still blocks GI* (`gap.py`, F + R1). Of the 37 genome copies the
  ceiling makes NC and F + R1 does not, 34 are incomplete, not
  contaminated. Their missing bp is almost all unbinned contigs ≥ 5 kb
  (22 Mb) that fusion did not merge.

### The frozen recruiter on all three sites (the `src` module; Skin is the holdout)

`final.py` calls `binner.recruit.recruit` on the logged runs exactly as the
pipeline does. On GI and Oral it reproduces the experiment code's frozen
numbers (180 and 235, with the same purity). NC, with bp-weighted purity in
brackets:

| | GI | Oral | Skin (holdout) | Three sites |
| --- | --- | --- | --- | ---: |
| `sam` runs (base) | 175 (0.9825) | 225 (0.9588) | 203 (0.9617) | 603 |
| F + R1, frozen | 180 (0.9802) | 235 (0.9557) | 210 (**0.9555**) | 625 (+22) |
| S4 alone (E061) | 176 (0.9828) | 226 (0.9599) | 206 (0.9631) | 608 (+5) |
| **S4, then F + R1** | **182 (0.9805)** | **237 (0.9567)** | **213 (0.9568)** | **632 (+29)** |

Secondary numbers for S4, then F + R1, against the base:
- NC at ≥ 2 kb: 191, 265, 234 = 690 (+21, from 669);
- MQ: 206, 296, 267 = 769 (+3);
- assigned fraction: 0.845, 0.530, 0.619 (base 0.833, 0.517, 0.609).

What was added, per site (GI, Oral, Skin):
- fusion merged 86, 105 and 124 components (16.7, 14.4 and 22.5 Mb);
- recruitment added 8,492, 41,514 and 5,815 contigs (8.0, 33.1 and 5.1 Mb),
  98–99% of them below v0's 1 kb floor;
- the recruiter took 4–11 minutes per site on the Mac, with other jobs
  running.

**Skin, the holdout.**
- *F + R1 alone fails Skin's purity guard by 0.0012* (−0.0062).
- *Recruitment of short contigs is clean there.* 93–97% of the 500–999 bp
  bp are correct.
- *Fusion is not.* The ≥ 5 kb band, mostly fused components, is only 60–63%
  correct. Of its wrong bp, 7.1–7.3 Mb are strains whose genome has no bin
  in the sample. The no-shared-family rule cannot see a strain component
  that carries no markers.

**S4 joins (the bundle rule).** S4 then F + R1 beats F + R1 alone on every
site (+2, +2, +3). S4's cleaner bins also keep Skin's purity inside the
guard: −0.0049 against the run's 0.9617, a margin of 0.0001.

### The learned arm against the likelihood recruiter (frozen, all three sites)

F + R2 at its frozen α = 0.05 against F + R1 frozen, both without S4. NC,
with purity in brackets:

| | GI | Oral | Skin (holdout) | Three sites |
| --- | --- | --- | --- | ---: |
| F + R1 (likelihood) | 180 (0.9802) | 235 (0.9557) | 210 (0.9555) | 625 |
| **F + R2 (learned)** | **181 (0.9801)** | **238 (0.9544)** | **215 (0.9543)** | **634** |
| difference | +1 | +3 | +5 | **+9** |

- **It gains on every site, the holdout included.** It recruits more bp
  (27, 59 and 34 Mb against 25, 47 and 26) at about the same precision.
  - The NC difference passes the pre-registered margin for the learned arm
    (+5 over three sites, no site worse by more than 2).
- **It costs purity.** Skin's purity falls 0.0074 against the run, outside
  the 0.005 guard, as F + R1's does without S4 (−0.0062). S4 + F + R2 was
  not measured.
- **What it learns.** Inputs and labels are the same as R1's (v0's own bins
  and background components, 4-mers, depth, length), plus dynamic
  fragment views. So the gain is a better decision on the same evidence,
  not new evidence: a learned non-linear boundary, where R1 assumes one
  negative-binomial profile and one 4-mer multinomial per bin.
- **What it costs.** Training takes 10, 66 and 27 minutes per site on the
  Mac's CPU, four of five trainings being for calibration. It needs PyTorch,
  which `src` does not have (D038).
- **Its weak point is rejection.** The softmax is overconfident on genomes
  it never saw, so it accepts nothing at α ≤ 0.02 on Oral.

**Precision of the added bp by length** (S4, then F + R1; share of the
band's added bp in the bin of its own genome copy, and Mb added):

| Band | GI | Oral | Skin |
| --- | --- | --- | --- |
| 500–999 bp (recruited) | 0.98–0.98 (6.5 Mb) | 0.86–0.90 (30.6 Mb) | 0.93–0.96 (4.2 Mb) |
| 1–5 kb (recruited, eligible) | 0.02–0.09 (1.2 Mb) | 0.30–0.34 (2.2 Mb) | 0.07–0.24 (2.7 Mb) |
| ≥ 5 kb (mostly fused) | 0.81 (17.1 Mb) | 0.83 (14.7 Mb) | 0.63 (20.8 Mb) |

Unbinned eligible contigs of 1–5 kb are mostly wrong. They are what v0's
clustering and selection already left out, often sequence shared with a
strain. They are under 3 Mb per site, so they cost little purity.

### End to end (logged runs, the Mac, from commit `b5e33dc`)

`configs/e062.yaml`: D032's default, then `dastool_tie_break: misfit`, then
recruitment with the frozen settings. `binbench run --depth
data/<site>/depth-sam.tsv.gz --label E062-recruit --threads 8`:

| Site | Run | NC | NC ≥ 2 kb | MQ | Purity | Offline (S4, then F + R1) | Recruit stage | Whole run |
| --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| GI | `20261210T003819Z-c6103f` | 182 | 191 | 206 | 0.9805 | 182, 191, 206, 0.9805 | 6 min | 32 min |
| Oral | `20261210T012423Z-985434` | 237 | 265 | 296 | 0.9567 | 237, 265, 296, 0.9567 | 9 min | 1 h 43 min |
| Skin | `20261210T030855Z-9a160e` | 213 | 234 | 267 | 0.9568 | 213, 234, 267, 0.9568 | 5 min | 1 h 9 min |
| **Three sites** | | **632** | **690** | **769** | | | | |

- Every number equals the offline one.
- Oral's and Skin's records say `dirty: true`. They started while this note
  and the docs had uncommitted edits. `git diff b5e33dc -- src configs
  pixi.toml pixi.lock` was empty, so the code and config were those of
  `b5e33dc`.
- The Mac swapped heavily during Oral's Leiden stage (8 workers, 16 GB of
  RAM), which explains its 78 minutes of Leiden against 14 on the VM's 32
  vCPUs. Recruitment adds 5–9 minutes per site, 11–19% of the run.

## Verdict and next

**Keep (D041).** S4, then fusion, then the likelihood recruiter gains +29 NC
over the three dev sites (603 → 632; GI +7, Oral +12, Skin +10). Every site
gains, and every site's purity falls by at most 0.005. The end-to-end runs
reproduce the offline numbers. It becomes the default configuration.

What it settles:
- **Recruitment works when it can say "none".** Explicit background
  components, a count model of depth and leave-one-bin-out calibration
  recruit sub-kilobase contigs at 86–98% precision.
- **Split genomes were the larger lever for long contigs** (fusion).
- **The keep is narrow on Skin.** Fusion, tuned on GI and Oral, merges
  markerless strain components there (7 Mb wrong). Skin's purity guard
  holds by 0.0001, and only with S4.
- **Deep learning gains here, as a classifier of the run's own bins.** The
  learned recruiter beats the generative one by 9 NC, holdout included.
  E059 trained representations of the same inputs and gained nothing.

**Next (recommended): E063, the learned recruiter in the product, with
strain-aware fusion.**
- Measure S4 + fusion + R2 against the new default, with the purity guard.
- Make fusion strain-aware. Per-assembly EM depth separates strains (E060),
  and fusion now reads only the plain columns.
- Calibrate per bin rather than per site.
- Decide whether PyTorch enters `src/binner` (an optional dependency, or
  inference ported to numpy).

The owner's point about dataset diversity stands. All of M3 was tuned on
three human CAMI II sites. CompleteBin's gains are on marine, plant and
real environmental data, and Arangasamy et al. found deep learning's gains
larger on real data. A more diverse dev site (CAMI II marine or plant
gold-standard assemblies, or a real multi-sample dataset scored with
CheckM2) belongs before M3's milestone run. It needs downloads, which is
the owner's call.

**Not tested:** v0's graph from 500 bp (the owner's suggestion to separate
the length floor from the representation). Recruitment already takes the
500–999 bp contigs at high precision without touching the graph. Putting
them in the graph would need full runs, and E049 found floors matter on
Skin.

## Errors and costs

- **Cost:** no cloud money. Everything ran on the Mac: about 12 hours of
  compute, of which the learned arm took about 3 and the end-to-end runs
  about 3.
- **Revisions during the design phase** (all before Skin's first score of
  the arm concerned; the plan section lists them):
  - the depth model became negative binomial;
  - fusion was added as an arm when the diagnosis found split genomes;
  - fragment calibration replaced the borrowed margins below 1 kb;
  - α = 0.1 was added to the grid;
  - step 2.4's ranking by depth and composition alone was not run. It was
    replaced by `diag_r1.py`'s breakdown of where recruitable contigs fail:
    the best component, the margin, the depth deviance or a marker
    conflict. That answers the same question for the recruiter actually
    used.
- **E059's recruiter had a division by zero:** a depth column constant over
  a sample's bins gave a zero spread. A floor of 1e-3 was added. Both R0
  numbers here use it.
- **A first end-to-end GI run started from uncommitted code** was stopped
  and deleted before it was logged. The logged runs all come from commit
  `b5e33dc`.
- **The learned arm's calibration accepts nothing at α ≤ 0.02 on Oral.**
  Its softmax is overconfident on bins it never saw. Only α = 0.05 was
  frozen.
- **CompleteBin's paper** was read from the local copy of the v4 preprint
  (bioRxiv refuses automated reading). A 2026 Nature Communications
  benchmark could not be read (login redirect).
