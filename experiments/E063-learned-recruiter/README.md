# E063 — The learned recruiter with open-set rejection, strain-aware fusion and per-bin calibration

Status: done (2026-12-10) · Verdict: keep (D042, D043): strain-aware fusion and the learned recruiter (numpy); +17 NC (632 → 649), confirmed end to end; the default
Branch: `exp/E063-learned-recruiter`, merged · Datasets: `cami2-gastrointestinal`, `cami2-oral`, `cami2-skin` (multi-split, dev)

## Question

Can recruitment after selection gain more NC genomes than D041's default
(S4, then fusion, then the likelihood recruiter: 632 NC) by:
- a learned recruiter with better open-set rejection;
- fusion that does not merge strains;
- calibration per bin instead of per site?

If the learned recruiter wins, how should it enter `src/binner`?

Why now (D041, D038; plan.md target 7):
- **The learned recruiter (R2) beat the likelihood recruiter (R1) offline**
  by 9 NC (+1, +3, +5; Skin was the holdout). It was measured without S4.
  It lowered purity, and its softmax is overconfident on genomes it never
  saw: at α ≤ 0.02 it accepted nothing on Oral.
- **Fusion merges strains on Skin.** About 7 Mb of fused bp there are
  markerless components of another strain whose genome has no bin. Skin's
  purity guard held by 0.0001. Fusion reads only the plain depth columns,
  while the per-assembly EM columns separate strains (E058, E060).
- **Calibration is site-wide.** Skin's margins (33–156) are 2–5 times
  Oral's (19–82). Held-out members of a strain pair set every bin's margin
  (E062's last lesson).
- **The ceiling is not used up.** Perfect recruitment gives 711 NC, so 79
  remain. On GI, the copies that F + R1 misses lack mostly unbinned
  contigs ≥ 5 kb that fusion did not merge (E062's `gap.py`).

## Research (2026-12-10)

- **No new recruiter has been released since E062's search.** 2026's new
  binners are QuickBin (residue recruitment, already read),
  SCGBinner (long reads, marker-guided contrastive learning), DCVBin (DNA
  language-model features, single sample) and MetaCoAG 1.3 (assembly
  graph). No SemiBin3 release was found.
- **Open-set rejection.**
  - The maximum softmax probability (MSP) is overconfident far from the
    training data. The energy score, −logsumexp of the logits (Liu et al.,
    NeurIPS 2020), separates unseen inputs better.
  - An IJCV 2025 analysis of open-set and out-of-distribution benchmarks
    (Vaze et al. line) found that scores sensitive to the logits'
    magnitude, such as the maximum logit, hold up at scale. Outlier
    exposure, training on known outliers, struggled at scale.
  - Temperature scaling is one score family. With temperature T, MSP
    ranks rows by the top-two logit gap as T → 0. Energy ranks rows by the
    maximum logit as T → 0 and is logsumexp at T = 1. Since E062 sets one
    threshold per length band from held-out false accepts, a monotone
    rescaling changes nothing. So the family is tested at its ends (MSP,
    logit gap, maximum logit, energy), not tuned.
- **Calibration per class.** Class-conditional ("Mondrian") conformal
  prediction calibrates each class apart. It needs many calibration rows
  per class, so clustered conformal prediction (Ding et al., NeurIPS 2023)
  pools classes with similar score distributions. Open-set conformal
  prediction (Xie et al., arXiv 2510.13037) first tests whether a point
  comes from any seen class. E062's leave-one-bin-out calibration already
  plays that role: held-out bins stand in for unseen genomes.

What this means here:
- **Combine a generative gate with a discriminative choice.** A
  discriminative network chooses well among known bins but cannot say
  "none". R1's negative-binomial depth model can: a contig whose depth
  does not fit the bin is atypical whatever the network says.
- **Mimic the open-set error the data actually make.** R2's wrong recruits
  should be strains of genomes without a bin: a bin's composition at
  another abundance. Synthetic outliers of exactly that form (a member's
  4-mers with its depth shifted per sample) target it. This is outlier
  exposure where the outliers are designed, not sampled from another
  dataset.
- **Calibrate in groups, not per bin.** Bins have too few held-out false
  accepts landing on them to calibrate one by one. Grouping bins by
  whether they have a close competitor, and splitting the false-accept
  budget α between the groups, keeps the site-wide rate ≤ α.

## Plan

Written before any E063 run (2026-12-10). Offline, on the Mac, on the
logged `sam` runs, with S4's bins (`scratch/E062/<site>/bins-S4-*.tsv`),
as in E062's `final.py --s4`. Truth is used only in this folder, to
diagnose and to score. The baseline is D041's default, reproduced offline
(182, 237, 213; equal to the logged runs `20261210T003819Z-c6103f`,
`20261210T012423Z-985434` and `20261210T030855Z-9a160e`).

### Step 1: diagnosis (truth; GI and Oral only)

1. **Where the remaining ceiling sits.** For each genome copy that perfect
   recruitment makes NC but the default does not: its missing bp by
   length band and by place:
   - a background component that fusion did not merge, and which test
     refused it;
   - unbinned and in no component;
   - below the floor and not recruited, and why (margin, deviance, best
     component);
   - in another bin.
2. **Fusion's errors.** For each fused pair and each unmerged pair whose
   component is a piece of the bin's genome, the tests that could separate
   them:
   - plain and per-assembly EM depth shape;
   - 4-mer JSD and marker overlap;
   - the share of the component's bp that R1 would accept into the bin if
     the component were not a competitor.
3. **Calibration exposure.** In the leave-one-bin-out rows, how
   concentrated the false accepts are by target bin, and what share land on
   bins with a close competitor.

### Step 2: arms (truth-free; operating points chosen on GI and Oral)

**Fusion** (each replaces or filters the default's rule; scored with R1
after it):
- *F-asm:* the default's shape test also on the per-assembly EM columns.
- *F-LR (fusion by recruitment):* a background component q joins bin B
  when R1, scoring q's members with q removed from the competitors, would
  accept at least a fraction f of q's bp into B. Margins, deviance limit
  and the marker rule are R1's. It uses all 20 depth columns, so a strain
  whose EM depth differs is refused. It is tested both as the fusion rule
  and as a filter on the default's rule.

**Calibration:**
- *R1-M (grouped calibration):* bins are grouped by whether another
  component of their sample is close to them, in 4-mer JSD and plain-depth
  shape. The thresholds are set on GI and Oral's step 1.3 data, before any
  arm is scored. Per length band, the false-accept budget α is split
  between the groups in proportion to their bins' bp. Each group's margin
  is the smallest whose false accepts landing on that group stay within
  its share. Bins without a close competitor should then recruit more,
  and the site-wide rate stays ≤ α.

**The learned recruiter**, trained on the frozen fusion's components (as
E062's `r2.py`: one network per site, masked per sample, 4-mer and depth
inputs, two dynamic fragment views per member):
- *Scores:* MSP (E062), the logit gap, the maximum logit and energy.
- *Gates:*
  - *typicality:* R1's depth deviance under the network's chosen bin must
    be within R1's χ² limit;
  - *agreement:* R1's best component must equal the network's choice.
- *R2-OE, designed outliers:* each epoch adds synthetic strains, labelled
  as an extra "none of these" class. They are members and fragments whose
  depth is multiplied per sample by log-normal factors (σ 0.3, 0.6 or 1.0,
  one per row).
- *Calibration:* as E062. Four models, each trained without a quarter of
  the selected bins, score those bins' members and fragments (with fresh
  depth). R1 scores the same rows with that quarter removed, so every rule
  gets one threshold per length band at false-accept rate α.
- *Not run:* deep ensembles of the final network. If time allows and R2
  keeps, they are a later arm.

**Order.** Fusion and calibration arms first, with R1 (minutes per site).
Freeze them on GI and Oral. Then R2's variants on the frozen fusion's
components (about an hour per variant on Oral). Freeze them on GI and
Oral. Then Skin, the holdout, scored once for each frozen configuration:
the non-learned one, and the same with R2.

### Step 3: `src` and end to end (only if a configuration keeps)

- The winners go into `src/binner` on `exp/E063-learned-recruiter`,
  behind config keys whose defaults keep D041's behaviour.
- **If R2 keeps, a decision comes first** (D038 kept PyTorch out). The
  options are PyTorch as an optional dependency, or a numpy port of
  training and inference. R2 trains per run on the run's own bins, so
  inference alone cannot be ported.
- Logged runs on all three dev sites, on the Mac, from a clean commit.
  They must reproduce the offline numbers.

### Decision rule (pre-registered)

Against D041's runs: 632 NC (GI 182, Oral 237, Skin 213), with purity
0.9805, 0.9567 and 0.9568. The measure is the harness's NC on all contigs,
with each frozen configuration scored once on all three sites.
- **Keep:** the chosen configuration gains **≥ 6 NC** over the three sites
  (1% of 632). It must gain on at least two sites, lose at most 2 on any
  site, and lower no site's bp-weighted purity by more than **0.01**
  against the default.
- **Change:** a gain of 1–5, or ≥ 6 that fails another condition.
- **Drop:** no gain.
- **The learned recruiter** joins the chosen configuration only if, frozen,
  it beats the same configuration with R1 by **≥ 5 NC** over the three
  sites. No site may be worse by more than 2, and the purity guard must
  hold. It brings PyTorch (or a port) and per-run training time.

**Why the purity guard changed (0.005 against the `sam` runs in E062;
0.01 against the default here).** The owner asked whether the guard
weighs purity too much against NC.
- *NC already bounds contamination.* Every counted genome has under 5%.
- *Volume, not quality.* A recruiter adds bp at a precision below the
  bins' own purity, so bp-weighted purity falls in proportion to the
  volume added. A fixed 0.005 guard caps volume even when what is added is
  mostly right.
- *Still far above the field.* At 0.01, every site stays above 0.946.
  SemiBin2's purity on the same sites is 0.896 (GI,
  `20261130T120351Z-ddeff6`), 0.840 (Oral, `20261129T165018Z-089711`) and
  0.809 (Skin, `20261130T120413Z-0656dd`).
- *Disclosure.* This revision is made knowing E062's learned-arm numbers
  (Skin −0.0074 against the `sam` run, without S4). To keep it honest, the
  verdict also reports every frozen arm under a 0.005 guard against the
  default.
- *A quality number beside it.* The verdict reports the implied precision
  of each configuration's added bp against the `sam` runs, from the
  harness alone: Δ(purity × assigned bp) / Δ(assigned bp). For D041's
  default it is 0.84 (GI), 0.87 (Oral) and 0.66 (Skin).

Secondary metrics (reported, not decisive): NC at ≥ 2 kb, MQ, assigned
fraction, recruited and fused bp with their precision by length band, and
runtime.

**Cost:** no cloud. Offline work and the end-to-end runs run on the Mac.

### Design-phase record (GI and Oral only; written before any Skin score)

**Step 1 found two things the plan did not expect** (`diag63.py`,
`diag_fa.py`; S4 bins; the default reproduced exactly on all three sites by
`default63.py`):
- *Fusion refuses most genuine pieces over one shared marker family.* Of the
  bp that the remaining ceiling copies lack, the largest place is
  background components of the copy's own genome that fusion's `d0` rule
  refused: 24.6 Mb on GI, 13.6 Mb on Oral, almost all ≥ 5 kb. On GI, 86
  such pairs (43.7 Mb) stay unmerged, 46 of them over exactly one shared
  family. The wrongly fused pairs (33 on GI, all strains) have a tiny
  plain-depth shape (median 0.03) but a large per-assembly EM shape
  (median 0.87, against 0.17 for correct fusions).
- *The leave-one-bin-out false accepts are mostly distant genomes, not
  strains:* 53% (GI) and 51% (Oral) distant, 34% and 43% strains. They land
  on few bins: 5% of bins take 94–95% of the false-accept bp. Those are
  bins covered (plain depth ≥ 1) in at most one (GI) to three (Oral)
  samples. Their depth profile is uninformative, so two genomes at the same
  low depth in one sample collide. A bin's closest 4-mer competitor being a
  strain did not predict false accepts (28% and 35% of their bp).

**Arms added because of it** (each before any score of it):
- *F2, fusion by recruitment* (`arms63.py`). R1 scores q's members with q
  removed. j* is the bin that is the best component for most of q's bp; q
  joins j* if that share is ≥ f and a marker rule passes. With R1's
  deviance test counted (`F2`), true pieces ≥ 5 kb fail it: 61 of 86 on GI
  get no j*. Counting the best component alone (`F2nd`) works. Fusion only
  (no recruitment after it):
  - on GI, `F2nd` at f = 0.5 with `d1` fuses 22.9 Mb at 97% precision, for
    183 NC; the default rule fuses 16.7 Mb at 75%, for 181;
  - on Oral, the same `F2nd` setting fuses 13.6 Mb at 96% precision, for
    231 NC; the default rule gives 232.
- *FU, the union.* `F2nd`, plus the default rule's pairs whose per-assembly
  EM shape is ≤ s, for the components `F2nd` leaves alone. This is the
  strain-aware fusion.
- *R1-T, a 4-mer typicality gate* (`base63.comp_g`): a contig may join a bin
  only if its 4-mer G statistic against the bin is within the bin's own
  members' and fragments' 1 − α_c quantile at its length band. The gate
  also applies in the calibration.
- *R1-M grouped by depth support,* replacing the planned grouping by 4-mer
  closeness, which step 1.3 showed does not predict false accepts. Bins
  are grouped by how many samples cover them (`g4`: 0–3 and ≥ 4;
  `g2-4`: 0–1, 2–3 and ≥ 4). The budget α is split by the bins' bp.

**Design results** (S4, then the arm, then R1; NC with purity in brackets;
the default gives GI 182 (0.9805) and Oral 237 (0.9567)):

| Arm | GI | Oral |
| --- | --- | --- |
| FU, f 0.7, `d2`, EM shape ≤ 0.3 | **187 (0.9816)** | **237 (0.9585)** |
| FU, f 0.5, `d1`, EM shape ≤ 0.3 | 185 (0.9822) | 237 (0.9583) |
| FU, f 0.7, `d2`, no EM filter | 187 (0.9799) | 238 (0.9569) |
| F2nd, f 0.5, `d1` | 184 (0.9826) | 235 (0.9585) |
| default fusion, R1-T α_c 0.01 / 0.02 / 0.05 | 182 / 182 / 182 (0.9805–0.9806) | not run |
| FU (0.7, `d2`, 0.3) + R1-T α_c 0.05 | **187 (0.9816)** | **239 (0.9567)** |
| FU (0.7, `d2`, 0.3) + R1-T α_c 0.02 | 187 (0.9816) | not run |
| FU (0.7, `d2`, 0.3) + R1-M `g4` / `g2-4` | 186 / 186 | 235 / 236 |
| default fusion + R1-M `g4` / `g2-4` | 181 / 181 | not run |

- **Fusion is frozen at FU (f 0.7, `d2`, EM shape ≤ 0.3).** It gains 5 on
  the design sites with purity up on both. Without the EM filter it gains
  one more NC on Oral but fuses at lower precision (0.87 and 0.86 against
  0.93 and 0.91 of all added bp). The filter is the strain-aware part, aimed
  at Skin's strain merges.
- **R1-M (grouped calibration) is dropped.** It frees the well-covered bins
  (their margins fall to 0), but the copies still short of NC sit in the
  poorly covered ones. It loses 1–2 NC on both sites.
- **R1-T joins at α_c = 0.05.** It is neutral on GI and +2 on Oral, where
  purity returns to the default's (0.9567).
- **The frozen non-learned configuration** is FU (0.7, `d2`, 0.3), then R1
  with the 4-mer gate at α_c = 0.05: GI 187, Oral 239 (+7 on the design
  sites).
- For energy and maximum-logit scores for R2, see the learned recruiter's
  design results below.

**The learned recruiter on the design sites** (`r2x.py`, `r2rules.py`;
trained on the frozen fusion's components; NC with purity in brackets;
the frozen non-learned configuration gives GI 187 (0.9816) and Oral 239
(0.9567)):

| Rule (score / gates / α) | network GI | network Oral | linear GI | linear Oral |
| --- | --- | --- | --- | --- |
| MSP / none / 0.02 (E062's rule) | 186 (0.9813) | 233 (0.9598), accepts nothing | 187 (0.9816) | 238 (0.9576) |
| MSP / none / 0.1 | 189 (0.9808) | 244 (0.9545) | 188 (0.9806) | 245 (0.9522) |
| MSP / typ / 0.05 | 189 (0.9812) | 241 (0.9543) | 189 (0.9808) | 240 (0.9529) |
| gap / typ / 0.02 | 188 (0.9815) | 243 (0.9580) | 188 (0.9815) | 244 (0.9574) |
| **gap / agree + typ / 0.02** | **188 (0.9816)** | **244 (0.9580)** | **188 (0.9816)** | **244 (0.9572)** |
| gap / agree + typ / 0.05 | 189 (0.9814) | 241 (0.9542) | 189 (0.9814) | 242 (0.9545) |

- *Gates:* `typ` is R1's depth deviance under the network's choice within
  R1's χ² limit; `agree` is R1's best component equal to the choice; `comp`
  is the 4-mer gate.
- **The generative gate fixes the open-set problem.** Without it, the
  network accepts nothing on Oral at α ≤ 0.05: its softmax is as confident
  on held-out bins as on its own. With R1's typicality and agreement gates
  it works at α = 0.02, and beats R1 on NC and purity on both design sites
  (188 vs 187, 244 vs 239).
- **The logit gap ranks better than MSP at low α.** The maximum logit and
  energy rank worst: at α = 0.1 with `typ` they recruit 2,123 contigs on
  GI, for 187 NC. The open-set literature's preference for magnitude-aware
  scores did not transfer: here the unseen genomes are close relatives,
  not far-off inputs.
- **Designed strain outliers (R2-OE) add nothing.** On GI they give equal
  or 1 fewer NC on every rule (e.g. 187 against 188 at the frozen rule).
  Oral was not run (an hour of training for a variant that loses on GI).
- **A linear softmax matches the network (`--linear`, an ablation added
  during the design phase).** It is one linear layer on the same inputs,
  views, folds and gates. At the frozen rule it gives the same NC on both
  design sites, and it is better calibrated: without gates it recruits at
  α = 0.01–0.05, where the network accepts nothing. **So the gain comes
  from discriminative training on the run's own bins with fragment views,
  not from depth.** The hidden layers add at most 1 NC at α = 0.1 and cost
  overconfidence.
- *Training time on the Mac* (five models: four folds and the final one):
  the network 14 min on GI and 68 on Oral, the linear model 5 and 33.

**Frozen (2026-12-10, before Skin): the learned recruiter is the linear
softmax, as `recruit: learned` in numpy (`src/binner/learned.py`).** The
rule is the logit gap with the agreement and typicality gates at α = 0.02,
after FU fusion. Its product form is a decision of its own (D042). A
linear softmax over one sample's components decomposes into one model per
sample, so it needs no deep-learning framework. Training per sample, with
a batch of 128, gives about the optimizer steps the shared network had.
The port is checked against the PyTorch runs on the design sites before
Skin: GI gives 188 (0.9815), against 188 (0.9816).

## Results

All offline work ran on the Mac. Truth was used only in this folder. Tools:
- `base63.py` replays D041's recruiter step by step on S4's bins, with hooks
  for the arms. `default63.py` checks that the replay equals the logged
  default runs on all three sites, and caches its state.
- `diag63.py` and `diag_fa.py` are step 1's diagnoses; `arms63.py` holds the
  fusion and calibration arms.
- `r2x.py` trains the learned recruiter (PyTorch, `ml` environment) and
  caches its outputs, and `r2rules.py` turns them into decisions.
- `final63.py` runs the `src` recruiter on a logged run, as the pipeline
  calls it.

### The holdout and the three-site comparison

Each frozen configuration was scored once on Skin. NC, with bp-weighted
purity in brackets:

| | GI | Oral | Skin (holdout) | Three sites |
| --- | --- | --- | --- | ---: |
| D041's default (logged runs) | 182 (0.9805) | 237 (0.9567) | 213 (0.9568) | 632 |
| E063 non-learned: FU, then R1 with the 4-mer gate | 187 (0.9816) | 239 (0.9567) | 214 (0.9612) | 640 (+8) |
| **E063 learned: FU, then the learned recruiter (numpy)** | **188 (0.9815)** | **244 (0.9570)** | **217 (0.9613)** | **649 (+17)** |

Secondary numbers for the learned configuration, against the default:
- NC at ≥ 2 kb: 196, 264 and 234 = 694 (default 191, 265 and 234 = 690);
- MQ: 207, 294 and 268 = 769 (default 206, 296 and 267 = 769);
- assigned fraction: 0.856, 0.533 and 0.616 (default 0.845, 0.530 and 0.618);
- implied precision of the bp added after selection, against the `sam`
  runs (Δ(purity × assigned) / Δassigned, harness numbers only): 0.945,
  0.899 and 0.930 (default 0.840, 0.871 and 0.658).

**Skin's strain merges are gone.** The non-learned configuration's added
bp on Skin hold 2.7 Mb of other strains (1.8 Mb of strains whose genome has
no bin), against about 7 Mb in D041's fusion. Skin's purity rises 0.0044.

**The learned recruiter against R1** (the same FU fusion): +1, +5 and +3,
which is +9 over the three sites (the rule asks ≥ 5, with no site worse by
more than 2). Purity is level on all three sites (−0.0001, +0.0003 and
+0.0001).

**Precision of the added bp by length** (the learned configuration; share of
the band's added bp in the bin of its own genome copy, then Mb added; the
default's are in E062's note):

| Band | GI | Oral | Skin |
| --- | --- | --- | --- |
| 500–999 bp (recruited) | 0.97 (11.5 Mb) | 0.83–0.89 (40.9 Mb) | 0.91–0.96 (5.2 Mb) |
| 1–5 kb (recruited, eligible) | 0.35–0.80 (0.9 Mb) | 0.51–0.55 (2.6 Mb) | 0.28–0.52 (1.0 Mb) |
| ≥ 5 kb (mostly fused) | 0.93 (35.0 Mb) | 0.95 (15.6 Mb) | 0.85 (16.0 Mb) |

- Fusion's precision rose from 0.81, 0.83 and 0.63 (D041) to 0.93, 0.95
  and 0.85. On GI it fused twice the bp (35.0 Mb, against 17.1 Mb).
- The remaining errors are mostly strains whose genome has no bin: 1.2,
  5.3 and 1.9 Mb.

### The product form and its check (D042)

`src/binner/learned.py` is the learned recruiter in numpy, one softmax
regression per sample. `final63.py` runs the `src` code on the logged runs
as the pipeline does. Against the PyTorch linear model (`r2x.py
--linear`) at the frozen rule:
- GI: 188 (0.9815), against 188 (0.9816);
- Oral: 244 (0.9570), against 244 (0.9572).

Training per sample first used the shared network's batch of 1,024. A unit
test then found the models under-trained: each sample's model got a tenth of
the optimizer steps. A batch of 128 restores them, and the numbers above use
it. On the Mac the five trainings take 2–3 min on GI, 5–8 on Skin and about
30 on Oral, which was swapping heavily.

The non-learned configuration's `src` code (fusion `union` and the 4-mer
gate) reproduces its GI number exactly: 187, 196, 207 and 0.9816.

### End to end (logged runs, the Mac, from commit `6d819d4`)

`configs/e063.yaml`: D041's configuration with `recruit_fusion: union`
and `recruit: learned`. `binbench run --depth data/<site>/depth-sam.tsv.gz
--label E063-learned --threads 8`:

| Site | Run | NC | NC ≥ 2 kb | MQ | Purity | Offline | Recruit stage | Whole run |
| --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| GI | `20261210T191952Z-a74ca6` | 188 | 196 | 207 | 0.9815 | 188, 196, 207, 0.9815 | 5 min | 20 min |
| Skin | `20261210T194025Z-2c6339` | 217 | 234 | 268 | 0.9613 | 217, 234, 268, 0.9613 | 11 min | 1 h 39 min |
| Oral | `20261210T211926Z-53f5b3` | 244 | 264 | 294 | 0.9570 | 244, 264, 294, 0.9570 | 26 min | 2 h 45 min |
| **Three sites** | | **649** | **694** | **769** | | | | |

Every number equals the offline one, and each record says `dirty: false`.
Oral's run swapped through its Leiden stage on the Mac, as E062's did.

## Verdict and next

**Keep (D043).** E063's configuration gains +17 NC over D041's default on the
three dev sites (632 → 649; GI +6, Oral +7, Skin +4), with purity up on every
site.
- The keep rule asked ≥ 6, gains on at least two sites, no site losing more
  than 2, and purity down at most 0.01. Purity rose, so E062's 0.005 guard
  holds too.
- The learned recruiter passes its own bar: +9 over the same configuration
  with the likelihood recruiter (+1, +5, +3; the bar was ≥ 5).
- The end-to-end runs reproduce the offline numbers. The configuration
  becomes the default.

What it settles:
- **Fusion was wrong in both directions.** Its marker rule refused genuine
  pieces over a split marker gene, and plain depth let strains in. Fusion
  by recruitment fixes the first. Per-assembly EM depth fixes the second,
  and Skin's purity recovers (+0.0044).
- **The calibration's false accepts are poorly covered bins,** not strain
  pairs. Calibrating per group of bins frees the wrong bins and loses NC.
- **Deep learning: the gain came from training on the run's own bins, not
  from depth.** A linear softmax matched E062's network and was better
  calibrated, so the product has no deep-learning framework (D042). A
  generative veto (the likelihood test) turned an overconfident classifier
  into a calibrated recruiter.
- **Purity is no longer the binding constraint.** With the guard relaxed to
  0.01, the chosen configuration still raised purity on every site. The
  added bp are 90–95% correct, against D041's 66–87%.

**Next (recommended): a diverse dev site, then M3's milestone** (plan.md
target 8). Every M3 gain was designed on three human CAMI II sites. CAMI II
marine (10 samples, per-sample gold-standard assemblies) stresses the binner
differently: more novel genomes, other community structure and other depth
profiles. It is the cheapest such site, at about 57 GB to download and
about $12 of Spot VM time for preparation, runs and the offline tools (estimated). There, check E062–E063's mechanisms
against SemiBin2: fusion, the learned recruiter, and its linear-against-deep
ablation. Then run the milestone on the sealed test sites. Downloading it
needs the owner's approval.

**Not tested:** deep ensembles of the network (the linear model removed the
reason); the designed outliers on Oral (they lost on GI); v0's graph from
500 bp (as in E062).

## Errors and costs

- **Cost:** no cloud money. Everything ran on the Mac: about 14 hours of
  compute, of which the PyTorch trainings took about 3 and the end-to-end
  runs about 4.
- **That was the wrong place to run it.** The waits made the owner's Mac
  barely usable for most of a day. The trainings, Oral's replays and the
  end-to-end runs belonged on a Spot VM: several times faster, for a few
  dollars. From E064 on, heavy steps run on the VM (STATE, lessons).
- **Design-phase revisions,** all recorded before Skin's first score
  (commit `f1a2725` for the non-learned configuration; this note for the
  learned one):
  - step 1's findings added fusion by recruitment and the 4-mer gate;
  - the planned grouping by 4-mer closeness was replaced by grouping by
    depth support;
  - the linear ablation was added and became the product form.
- **The fusion-by-recruitment test first counted R1's deviance:** it
  refused most genuine pieces ≥ 5 kb. Counting the best component alone
  (`F2nd`) was the variant carried forward.
- **The union fusion's unit test** first fused the toy community's
  genome-without-a-bin into a bin, because nothing else could explain it.
  Real samples have many background components, and the design sites show
  0.93–0.95 precision. The limitation is documented in `binner.recruit`,
  and the test gives that genome a second component, as real data do.
- **A harness call broke when `src`'s scorer changed signature** (the first
  Skin attempt of the non-learned configuration crashed before scoring).
  Fixed and rerun; nothing was scored twice.
- **The Mac swapped heavily** (up to 18 GB) during Oral's trainings and
  checks, which slowed them 2–3 times.
