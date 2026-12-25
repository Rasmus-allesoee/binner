# Decisions

Newest first. Record decisions that change direction, defaults or rules: the
decision, why, the alternatives considered, and when to revisit. Numbering
continues from dl_binner's D016, so every D-number is unique across both repos.

## D060 — 2026-12-25: the taxonomy mode recruits with its own labels (T-rec); fragment views stay off (E076)

**Decision.**
- *Keep:* `taxonomy_recruit: true` joins `configs/taxonomy.yaml` (`binner.taxrecruit`, E076).
  After the genus split, each unbinned contig of the encoder's pool joins the nearest bin of
  its sample if it carries that bin's majority Metabuli species, repeats none of its marker
  families, its own-sample depth or its sequence, and at least half of its binned neighbours
  are in that bin. minimap2 joins the default environment for the sequence test.
- *The default does not change:* T-rec needs the Metabuli + GTDB R226 taxa file (D049).
- *Modify, not kept:* short-fragment views for the encoder (`encoder_fragments`, off): MQ and Q
  rose in all six probe runs and on the cohort (+6, +0.5%), but NC +2 is within the seed spread.

**Why.** E076's pre-registered VM rule, paired on seed 8 against the same run's bins without
T-rec's additions: cohort 334 against 322 NC (held out 203 against 200, MQ +20, Q +2.6%),
Oral real 79 against 75 at purity 0.8475 against 0.8519 (guard −0.01), the stage 1.4 minutes.
Against the default the mode is now +11 NC on the cohort and +9 on Oral real. Every
truth-free recruiter for the default failed Oral real's strain guard (bp precision 0.32–0.52),
because labels from the run's own bins are species-level; reference species labels are what
make recruitment safe enough.

**Alternatives.** An embedding recruiter for the default (R-emb; ceiling +10 cohort, fails
Oral real truth-free); a cross-sample homology recruiter (ceiling +5); more encoders in the
pool (E073: +2 held out). Fragment views as the default: NC gain unproven.

**Revisit** if the milestone's gold-standard suite or marine real shows the mode losing purity,
or if a light reference (a much smaller database) can label contigs well enough to bring T-rec
into the default.

## D059 — 2026-12-24: E076 is a recovery upgrade chosen by its evidence-limited ceiling; the milestone runs last (the owner)

**Decision.**
- *Order:* E076 is a recovery upgrade, not the M3 milestone. This reverses D058's recommendation
  and restores D056's order: upgrades first, then the milestone once, starting by 2027-01-06 at
  the latest, with about $10 reserved. The owner decided it.
- *How candidates are chosen:* before anything is built, each candidate's evidence-limited
  ceiling is measured on the Mac: what a model fitted on truth gains on Oral real using only the
  evidence the mechanism would see (plus the cohort by `checkm2-counts` where it applies), with
  label oracles checked for leaks. The candidate with the largest ceiling is built, if it clears
  a bar written before the checks.
- *Other data:* a mechanism that is neutral on our tiers may still help on data with properties
  they lack. Weigh that when a candidate targets such a property, and add a dataset when that is
  worth its cost; do not assume it otherwise.

**Why.**
- *Running the milestone now means paying for it twice:* it would have to run again after a
  successful upgrade, and its reserve and deadline are already protected.
- *Money allows several upgrades:* recent upgrades cost about $4–8 each and about $38 is left, so
  after the reserve the limit is time before 2027-01-06, not money.
- *E074 and E075 were chosen from a perfect-oracle room* (+31 NC for perfect cleaning) that no
  evidence could reach (+2 to +3, E075's recheck). Measuring the evidence-limited ceiling first
  costs hours on the Mac; a dropped upgrade costs days.

**Alternatives.** The milestone now (D058's recommendation): rejected for the double cost.

**Revisit** if no candidate clears its bar, or by 2027-01-06, when the milestone starts.

## D058 — 2026-12-24: no evidence separates the look-alike contigs; the M3 milestone is recommended next (E075)

**Decision.**
- *Drop:* nothing from E075 enters `src/binner`. Its gate failed on both routes: on Oral real no
  evidence raises the supervised AUC for the default's flagged contigs to 0.90 (the assembly
  graph 0.769, amino-acid usage 0.745, protein-hit identity 0.749, Metabuli genus and species
  0.784, all together 0.804, from 0.746), and no mechanism reaches 85 true NC (best 77 with
  reference labels, `20261224T013023Z-7784f6`; graph completion 73, `20261224T012948Z-2cf11a`;
  graph cleaning 68, `20261224T012959Z-92c84e`). GenomeFace and paired-end links were skipped by
  their pre-registered conditions. No VM time was spent.
- *Recommended next (the owner decides by the prompt):* the M3 milestone (plan target 20), moved
  forward from "last" (D056): the gold-standard suite and the taxonomy mode on the encoder, marine
  real (holdout) and the sealed test sets. The credits left after it go to one final upgrade
  chosen from what the milestone shows.

**Why.**
- *The contamination and selection rooms are closed on current evidence.* E074 and E075 together
  tested embedding, depth, GC, gene content, the assembly graph, coding composition, protein-hit
  identity and reference taxonomy; with truth labels the best separation is 0.80. The leftover
  contamination is mostly chimeric contigs (half the extra DNA in near-miss bins; dropping them
  all, an oracle, adds 3 NC) and other species of the bin's genus (CAMI's true labels separate
  known foreign contigs at 0.86; recheck in E075's note); other-genus contigs are already separable on the cohort (AUC 0.889 against
  genus labels). Selection has no room by truth (`sel75.py`: none of 21 missed CheckM2-NC
  candidates is a true NC genome the bins lack).
- *The graph is weak evidence on real assemblies.* MEGAHIT's own k141 graph (rebuilt exactly)
  joins only a fifth of the binned contigs, and its joins cross genomes about half the time.
- *The milestone was always required,* has not yet run on the encoder, and measures the one
  mechanism with large real gains so far (the genus split: +21 NC on the old default). Running
  it now secures the headline numbers while the credits last; a final upgrade, if kept, then
  re-runs only the dev tiers and the affected milestone parts.

**Alternatives.** Another upgrade first: a larger ensemble of diverse encoders (E073: six
different models' NC genomes cover 141 on the probe against A0's 125, but the pooled pair
realised +2 on held-out samples), or a learned recruiter's truth ceiling for completion (Oral
real has only 8 incomplete near misses). Both have weak realised evidence; either is the final
upgrade if the milestone points there.

**Revisit** if the milestone shows a regression on the gold-standard suite or a large gain for
the taxonomy mode: the final upgrade then targets it.

## D057 — 2026-12-23: the contig-level cleaner is dropped; next, new evidence for look-alike contigs (E074)

**Decision.**
- *Drop:* neither CheckM2-scored selection nor a contig-level cleaner enters `src/binner`.
  E074's gate G1 failed: no cleaner reaches +15 NC on the cohort even by CheckM2 (−5 to +1),
  and selection's +11 there (by `checkm2-counts`) comes with −4 NC on Oral real by truth
  (`20261223T170556Z-6be0b0`).
- *Kept as an experiment tool:* `checkm2-counts` (E074's `cm2.py`), CheckM2 1.1.0's models
  scored from per-contig counts: 98% NC agreement with CheckM2 on the cohort, 753 bins in 6 s.
  Experiments may use it to score cohort binnings on the Mac; decisions still use CheckM2 itself.
- *Next (E075):* new kinds of evidence for contigs that look like their bin's genome, tested
  with E074's yardsticks before any build: the assembly graph and a pretrained composition model
  (GenomeFace), with genus labels as the reference point.

**Why.**
- On Oral real, CheckM2's contamination calls are real (purity 0.85 in bins it rates > 90% /
  5–10%), but CheckM2 cannot judge cleaning: with a perfect ordering of the contigs, letting it
  choose how many to remove gives 73–75 NC against 93 for removing exactly the flagged ones.
- The contamination is look-alike: trained on truth labels, gradient boosting reaches AUC 0.75
  and a set network 0.79 on our features (embedding, depth, GC, gene content); the best removal
  threshold gives +1 NC.
- On real data too, CheckM2-guided removal takes the genome's own DNA: about half of what
  selection removes from cohort bins carries the bin's own species label (Oral real: species
  labels 62% own, truth 56% own).

**Alternatives.** Promote selection on its cohort gain alone (the gain is by the evaluator it
selects with, and the only truth tier shows a loss); a set network trained on synthetic
contamination (its supervised upper bound already fails); Deepurify (a reference-lineage split,
the same information as the taxonomy mode, which the milestone measures).

**Revisit** if a new evidence source separates look-alike contigs (supervised AUC well above
0.79 on Oral real); the cleaner's policy would then use that evidence, not CheckM2, to stop.

## D056 — 2026-12-23: recovery upgrades before the M3 milestone; E074 is a contig-level cleaner

**Decision.**
- *Order:* the remaining credits go to recovery upgrades first. The M3 milestone (the
  gold-standard suite on the encoder, the taxonomy mode on the encoder, the sealed test sets)
  runs once, last, on the final default. About $10 stays reserved for it. It starts by
  2027-01-06 at the latest, or earlier if the next upgrade would cut into the reserve.
- *Next upgrade (E074):* a contig-level cleaner, chosen with the owner. Its core finds the
  foreign contigs in complete bins: a heuristic scorer and a learned one trained on synthetic
  contamination (transferred from single-cell doublet detection), with CheckM2's models judging
  each removal; Deepurify is the published baseline. The quick first half is selection by
  CheckM2's models over the candidate pool (Binette's design). Truth on Oral real first, then
  the cohort, with a gate before any build.
- *Research scope:* audits look beyond binners, at adjacent and distant fields whose methods
  could transfer (here doublet detection, outlier exposure, learning from label proportions).
- *Public weights:* downloading public tools, databases and model weights (GenomeFace's,
  Deepurify's) needs no owner OK.

**Why.**
- *Order:* a milestone run now would have to be repeated after every kept upgrade, and the
  credits, not the date, are the limit. One milestone at the end reports the final binner for
  the price of one.
- *Target* (`near74.py`, run `20261222T225534Z-be5ab7`): 60 of the default's cohort bins are
  over 90% complete with 5% or more contamination, against SemiBin2's 36, while incompleteness
  is now our strength (86 bins at 70–90% and < 5%, SemiBin2 140). Our 107-marker estimate sees
  under 5% contamination for 31 of the 39 picked bins at 5–10%; recruitment adds only about 1%
  of their bp. The selection is blind to exactly the bins that are one cleaning away from NC
  (upper bound +40). On Oral real, perfect contig-level cleaning was worth +31 NC where
  re-choosing whole candidates was worth +6 (E070), so the cleaner, not the selection, is the
  core.

**Alternatives.**
- *More encoders or richer views:* E073 measured +2 NC on held-out samples; diminishing.
- *The taxonomy mode on the encoder:* opt-in and heavy (378 GB); it is measured in the
  milestone, not chosen as the next default upgrade (the owner prefers the default).
- *Completing incomplete bins:* the class shrank from 164 to 86 with the encoder, and E070
  found its losses in clustering, where no specific mechanism is known.
- *GenomeFace's pretrained composition:* kept for a stalled encoder; its weights are public
  and need no OK.
- *A lighter marker panel (GTDB's 120):* likely the same blind spot, since the cause is partly
  assembled marker sets.

**Risks.** Circularity: selecting by CheckM2 inflates CheckM2-scored gains, so Oral real's truth
must confirm them (D051). Run time: annotating every contig would add about 45–60 minutes on
the cohort; annotate only contigs of candidates that matter. Licence: CheckM2 is GPL-3.0; ask
the owner before its code enters `src/binner`.

**Revisit** if E074's gate fails (stop and report the next candidate), or if the credits fall
to the reserve earlier than planned.

## D055 — 2026-12-23: two in-batch encoders per sample, pooled as candidates, are the default (E073)

**Decision.**
- *Default:* `configs/default.yaml` is E073's `e073-val-pool`: D054's default with two encoders
  per sample trained with in-batch negatives (`encoder_loss: ntxent`, batch 1,024 contigs,
  temperature 0.1, 400 epochs, E071's depth augmentation on one view), one kNN graph and Leiden
  grid per encoder, and all their clusters in one candidate pool (`ensemble: pool`).
  `configs/taxonomy.yaml` is rebased on it (not yet scored on the encoder).
- *Results:* real gut cohort 325 NC, MQ 532, Q 413.1 against 309, 534, 411.3
  (`20261222T225534Z-be5ab7`), 123 minutes instead of 139; Oral real 75 NC, purity 0.8447
  against 71 and 0.8476 (`20261223T025721Z-3f1f0c`), 55 minutes instead of 142. Every line of
  the pre-registered rule holds.
- *Read candidly:* on the five cohort samples that did not choose the arm the gain is +2 NC
  and +0.6% Q; most of the +16 is the probe's chosen luck (the same seeds and inputs). The
  upgrade is real as speed at no loss, small as recovery.
- *Kept in `src` for the record configs:* the hinge loss (E071/E072's recipe) and `concat`.

**Why.** It is no worse than the old default on every measure that matters and faster on
both real tiers; on Oral it is 2.6 times faster.

**Alternatives.** One in-batch member (321 NC in 57 minutes, but held out MQ −8 and Q −2.0%,
failing the speed rule's Q line); four members in concat (130 NC on the probe with both seed
sets, not validated because the pair passed its gate); keeping A0 (slower, no better).

**Revisit** if the gold-standard suite (the M3 milestone) loses against D054's encoder, or a
future rule with new seeds shows the pair below one member. Rules for a recovery keep now ask
for the gain on held-out samples and validate with seeds the probe did not use.

## D054 — 2026-12-22: the encoder is the default; its speed is not yet fixed; the gold suite waits for E073 (E072)

**Decision.**
- *Default:* `configs/default.yaml` is E072's `e072-promote`: v0 on `features: encoder`
  (`binner.encoder`, E071's recipe in the product, PyTorch CPU), the pooled pass (D046) and a
  Leiden grid without resolutions 70, 90 and 110 (60 runs instead of 96; arm R).
  `configs/taxonomy.yaml` is the new default plus the genus split (D049).
- *Results:* real gut cohort 309 NC, MQ 534, Q 411.3 (old default 221; SemiBin2 265;
  `20261222T001404Z-de4d4c`); Oral real 71 NC, purity 0.8476 against 73 and 0.8478
  (`20261222T020917Z-1e4229`); marine real held in E071. Every pre-registered rule passes.
- *Input:* the default needs each sample's halves' depth (`binner depth sample --halves`, from
  the SAM it already reads; `binner run --split-depth`). No second mapping.
- *Speed not reached:* every cheaper training recipe lost NC (fewer negatives, fewer steps,
  smaller batches, one model for all samples). Training takes 98 minutes on the cohort and 121
  on Oral (16 vCPUs); the whole run is about six times the old default's time on Oral.
- *Gold-standard suite:* deferred to one milestone run after E073, reported (D051).

**Why.** The encoder is the largest gain measured on real data (+88 NC on the cohort) and holds
the purity guard. Speed matters, but the cheap recipes cost 7–61 NC on three samples.

**Alternatives.** Keep the old default until training is fast (rejected: users would lose 88
NC on real cohorts for a speed problem with known fixes to try); promote the full grid (307 NC,
misses the line; R passed its own rule); a joint model for all samples (64–86 against 125 on
the probe).

**Revisit** when E073 tests in-batch negatives (more pairs per step for the same compute) and
full use of the vCPUs; if a recipe matches A0 in a quarter of the time, it replaces it.

## D053 — 2026-12-21: a learned contrastive encoder replaces v0's features on real data; it becomes the default once it is a fast product stage (E071)

**Decision.**
- *Kept:* a per-sample contrastive encoder (SemiBin2's training, reimplemented and checked
  against its saved model: two halves of a long contig as a positive pair, random pairs as
  negatives, a 512-512-100 MLP over 4-mers and depth) embedding every contig from 1 kb, as v0's
  features; v0's graph, Leiden grid, selection, recruitment and the pooled pass follow.
- *Results:* real gut cohort 312 NC against the default's 221 and SemiBin2's 265 (Q 398.8
  against 378.9; ahead in every sample, +61 on the five samples outside the probe); the pooled
  pass adds MQ +16, Q +7.9 and stays. Oral real 73 = 73, purity −0.007; marine real
  (holdout) 88 against 90, purity +0.002. Every pre-registered rule passes.
- *Not yet the default:* the encoder is an experiment script (`enc71.py`) that reads split
  depth from E066's tool, and it trains for hours (2.5 h on marine's ten samples, 16 vCPUs).
  E072 ports it into `src/binner` (PyTorch, D052), makes split depth in `binner depth`, cuts
  the training time, validates once and promotes it; the gold-standard suite runs then.
- *Removed:* `depth_own_weight` (it lost MQ and Q on all eight samples); `features: file`
  stays, to compare any embedding inside v0.

**Why.** The cohort's losses were a representation problem (E070, D050): real genomes vary in
depth along themselves across people, and v0's fixed depth weight cut those parts off. A
learned embedding fixed it; a hand-made reweighting did not hold up beyond three samples.

**Alternatives.** Promote now with `features: file` (rejected: the default would depend on an
experiment script and an external split-depth tool); port the slow recipe first and speed it
up later (rejected: two validations of one change); the augmentation variant `aug` (122 against
124 on the probe, best MQ and Q; kept as a later candidate).

**Revisit** if the faster recipe in E072 cannot hold 309 NC on the cohort, or if a real cohort
with shared strains (one person over time) shows a loss.

## D052 — 2026-12-19: PyTorch may enter `src` when it is the better tool (lifts D042's rule)

**Decision.** A learned component may use PyTorch inside `src/binner` (as an optional or a
default dependency) when it is better than a numpy version: faster to train, more accurate or
much simpler. D042's rule (numpy, scipy and numba only) no longer binds. The cost still counts:
the install size, an Intel-Mac solve and the CPU-only path must be checked when it enters.

**Why.** The owner (2026-12-19): PyTorch is fine if it is superior. E071's encoder is a
SemiBin2-sized MLP trained per sample; a numpy port would cost work and speed for no gain.

**Revisit** if PyTorch's install breaks a supported platform.

## D051 — 2026-12-19: the real cohort decides NC, the real-assembly tier guards purity, the gold-standard suite is reported at milestones (E071)

**Decision.**
- *Real cohort* (`prjna820119-megahit`, CheckM2): a promotion must raise NC over the default,
  with Q not lower. Settings chosen on a probe subset are checked on the samples outside it.
- *Real-assembly tier* (Oral design, marine holdout; truth): the purity guard. A promotion is
  vetoed if bp-weighted purity drops by more than 0.01 on either site. NC there is reported; a
  fall over 10% sends the change back for an adaptive version rather than vetoing it, because
  CAMI II's samples share their strains and so reward cross-sample depth unrealistically.
- *Gold-standard suite* (GI, Oral, marine gold standard): no longer run per experiment. It is
  reported at milestones, for comparison with published CAMI II numbers.

**Why.** E070 showed the CAMI tiers ranked us 72–78% ahead of SemiBin2 while real reads put us
17% behind. The gold standard overstated recovery three- to fourfold (E066) and its largest gain
(E065's pooled pass, +136 NC on marine) did not transfer to real contigs or the real cohort. The
real-assembly tier keeps the one thing the cohort lacks: truth, so purity is measured where
CheckM2 sees only marker genes. Credits are short (about $56 to 2027-01-12), so every tier run
must earn its cost. The owner left the choice to the agent.

**Alternatives.** Drop the real-assembly tier instead (no purity check left on realistic
contigs); keep all three (cost, and a tier that misleads gets a vote); add a second real cohort
as holdout (the best long-term option, deferred for cost).

**Revisit** when a second real cohort is affordable, or if a CheckM2-passing change is later
found to have lowered purity on real data.

## D050 — 2026-12-19: on a real cohort SemiBin2 leads; the real cohort joins the decision suite, and the next upgrade is the representation (E070)

**Decision.**
- *E070's Q1 is lost.* On eight real human-gut samples (Han et al.'s Human gut II, NovaSeq,
  our MEGAHIT assemblies, CheckM2 1.1.0) SemiBin2 gets 265 NC against the default's 221
  (0.83; runs `20261219T050542Z-4405ef`, `20261218T235849Z-71a4db`). Our SemiBin2 run matches
  Han et al.'s per-sample yield (33.1 against 32.6), so the comparison is fair. The default
  is unchanged: nothing tested in E070 beats it in the reference-free setting.
- *Q2 keeps the genus split* (D049 stands): the taxonomy mode gives 242 NC, 545 MQ and Q 421.5
  against 221, 512 and 378.9, and leads SemiBin2 on MQ, Q and species reached.
- *The real cohort `prjna820119-megahit` joins the decision suite as a third tier,* scored by
  CheckM2: NC headline, MQ and Q beside it. A config is promoted only if it wins NC overall on
  the gold-standard and real-assembly tiers and loses no NC on the cohort. The CAMI tiers keep
  guarding purity, which CheckM2 cannot see on contigs without its marker genes; a mechanism
  that selects with CheckM2-like gene content is judged on the CAMI tiers only (E070's
  circularity note).
- *The next upgrade targets the representation* (plan.md target 15, E071). Of the 87 genomes
  SemiBin2 makes NC and the default does not, 68 never form a candidate in v0's pool (CheckM2
  on the closest candidates): the best reach about 82% completeness at 0.6% contamination,
  and the missing contigs are long, atypical in own-sample depth and GC, and mostly the
  genome's own (79% carry its genus). 19 are selection errors (12 contaminated bins chosen
  over clean NC candidates). SemiBin2's learned clustering alone gets 244.
- *The pooled pass stays in the default for now.* On the cohort it adds no NC, 16 MQ and Q 7.7
  at 2.2 times the time and 2.8 times the memory. By E070's rule its value on real cohorts is
  E071's first question; E071 measures it on the new representation.

**Why.** Every design since M2 was chosen on CAMI II, whose simulated coverage is uniform
along each genome. Real genomes vary in depth and composition within themselves (14% of the
bp of genomes both binners recover lies more than 0.3 from its genome's median log depth), and
v0's depth-heavy features cut those parts off at every Leiden resolution. A learned embedding
can learn that variation from the run's own contigs; E044 and E067 found no gain from one on
CAMI, where there is no such variation to learn. The cohort tier makes such gaps visible before
a promotion instead of after.

**Alternatives considered.**
- *Completing bins by recruitment* (E062–E063's mechanism, loosened): it adds single contigs
  one at a time against a model of the bin, and the missing parts are exactly the contigs that
  model calls atypical; loosening it was calibrated against CAMI purity. Kept as a control.
- *Contamination first* (a gene-content quality estimate in selection, or SemiBin2's
  marker-guided reclustering): 19 of the 87 at most, and the genus split already covers it in
  the taxonomy mode.
- *Feature knobs* (lower `depth_weight`, SemiBin2's 2.5 kb length rule): cheap controls in
  E071's probe; on their own they would trade CAMI's tiers for the cohort.
- *Treating CheckM2's lead as an artefact:* a label check bounds SemiBin2's foreign additions
  at about a seventh of the added bp, so most of the gap is real.

**Revisit** if E071's probe shows that SemiBin2's embedding inside v0's pipeline does not
recover the clustering losses (then the loss lies in v0's graph or selection, not in the
features), or when a second real cohort from another habitat is added.

## D049 — 2026-12-18: the taxonomy mode becomes the genus split, an opt-in config beside the reference-free default (E069)

**Decision.**
- *E069 passes every check of its pre-registered rule, so the genus split is kept.* After the
  final join, each bin keeps, per sample, its majority genus and its unlabelled contigs.
  Contigs of other genera leave the bin, or become a bin of their own from 200 kb. The config
  key is `taxonomy_split` (`off` by default; `genus` or `species`).
- *`configs/taxonomy.yaml` is the reference-assisted mode:* the default plus
  `taxonomy_split: genus` (digest `8b19dd4b9682`). A test keeps it equal to the default apart
  from the split. It needs a taxa file, for example from Metabuli 1.2.0 with GTDB R226.
- *`configs/default.yaml` does not change.* It stays reference-free and affordable. This
  follows the owner's rule for E069 (2026-12-17): a method that needs a very large database
  is an opt-in switch, and its numbers are still reported. It narrows D048's "may become the
  default" for this mechanism, because its reference is 378 GB.
- *The genus split replaces D034's species candidates in the mode* (`configs/e055-taxonomy.yaml`
  stays as the record). `taxonomy_candidates` stays in `src`, off by default. It loses with real
  labels on a real assembly, but it is the best use with perfect labels, so better labels
  could bring it back.
- At M3's milestone, `configs/taxonomy.yaml` runs on the test sites beside the default
  (D035), reported apart and compared with reference-assisted tools.

**Why.**
- *Real assemblies:*
  - Oral (design): 73 → 80 NC, real NC 67 → 74, MQ 107 → 112, purity 0.848 → 0.855; it wins 7
    genomes and loses none.
  - Marine (holdout, scored once): 90 → 89 NC, MQ 109 → 112, Q 93.5 → 97.6, purity
    0.907 → 0.917.
- *Gold standard:* GI 190 → 194, Oral 253 → 256, marine 299 → 301 (the suite 742 → 751).
- *Genus labels are as good as perfect for this use:* the genus split gives 80 NC with
  Metabuli's labels and 79 with perfect ones. Species labels divide strain-rich species,
  because GTDB splits NCBI species, so the species split loses genomes (71).
- *The product reproduces the offline split exactly* (run `20261218T022730Z-49be87`: the same
  293 bins). The split takes about a second.

**Alternatives considered.**
- *Species candidates (D034) on real assemblies:* 72 against 73. Metabuli names 1,652 species
  for Oral's 236, so each genome's candidate is fragmented. With genus candidates beside
  them, 75 with 5 genomes lost.
- *Candidates and the split together:* 78 with 5 lost. The split alone has no losses.
- *DNABERT-S as composition beside TNF:* it fails its probe gate (kNN share +0.003 against
  +0.02).
- *Making the split the default:* it wins on both tiers, but labelling needs a 378 GB
  reference and hours of classification, so it stays an opt-in (the owner's rule above).
- *A habitat database* (Metabuli's 42 GB oral `hrom`): not run. The binner is for every kind of
  sample, so a habitat database answers the wrong question (the owner, 2026-12-17).

**Limits.**
- CAMI II's genomes are in GTDB or close to it (median species score 0.90).
- The split's failure mode is the novel genome. On marine's real assembly it lost three nearly
  pure bins whose contigs scatter over 9–38 genera.
- Real samples hold more novel genomes, so on real samples this gain is an upper bound until a
  real cohort measures it.

**Revisit when** a real cohort scored with CheckM2 shows the split costing genomes without a
close reference (then add a label-coherence guard), or a smaller general reference or a label
refiner makes labelling cheap enough for the default.

## D048 — 2026-12-17: the per-overlap learned linker is dropped; reference-assisted mechanisms may enter the default (E068; owner)

**Decision.**
- *E068 fails its pre-registered gate, so the learned linker is dropped and D046's linker
  stays.* On Oral's real assembly, gradient boosting fitted on true labels (out of fold by
  genome) separates one genome from two at AUC 0.849 (divergence 0.737; depth across
  samples carries the signal), but its link decisions make at most 117 genomes reachable
  with clean pieces, against the gate's 130 and the default's 116. Perfect decisions on the
  same candidates reach 147. Truth-free labels from v0's own bins were 65% right and gave a
  model at AUC 0.633, below divergence. Steps 4–5 (the pooled pass, marine) were not run.
- *Reference-assisted is no longer a reason to rank an upgrade lower* (the owner,
  2026-12-17: the tool is for researchers' real samples, so what counts is recovering the
  most genomes at the highest quality). This changes D033–D035 and D047's deferral:
  - a mechanism that uses a declared reference (GTDB taxonomy, a model pretrained on
    reference genomes) may become `configs/default.yaml` if it wins on the decision suite;
  - every such number names its reference and the reference's overlap with the
    benchmark's genomes as a limitation: on CAMI II a reference gain overstates what novel
    genomes get (E054: perfect taxids add 43% NC);
  - the reference-free configuration stays a named config, is reported beside the default,
    and is what is compared with reference-free tools (SemiBin2, COMEBin); the default is
    also compared with reference-assisted ones (TaxVAMB);
  - a real cohort scored with CheckM2 is where a reference-assisted gain is finally judged.

**Why.**
- Clean pieces need about 99% right links: perfect decisions plus 1% of the wrong
  candidates already fall from 139 to 129 genomes, and pieces are connected components, so
  a wrong link merges two genomes. The linker's wrong candidates are 76% strains of one
  species, which only depth separates, and a short contig's depth is a few reads.
- The default's lost genomes on real assemblies sit in bins mixed mostly with other species
  and genera (E067: 40 of 49 partners). Species labels separate exactly those, and v0's
  taxonomy mode already exists (D034: +60 NC over three gold-standard sites).

**Alternatives considered.**
- *A linker that decides over pieces, not overlaps* (agglomerative merging with evidence
  pooled over all overlaps between two pieces and the pieces' own depth): plausible, since
  pooled evidence is far less noisy, but a multi-day build for at most about +15 NC on
  Oral's real assembly, and it still has to separate strains by depth.
- *A graph neural network over the overlap graph* (GNNome's design): its input would be the
  same per-overlap evidence, and the bottleneck is strains that this evidence cannot
  separate, not how the evidence is combined.
- *Keeping reference-assisted results apart for good* (D033): honest on CAMI II, but it
  would keep from users the mechanism most likely to help them on real samples.

**Revisit when** a real cohort shows the reference-assisted gain does not hold on novel
genomes, or a piece-level linker becomes the cheapest remaining gain.

## D047 — 2026-12-17: the next upgrade is a learned linker; representation, graph propagation and chimera splitting are dropped on real assemblies (E067)

**Decision.**
- *E068 builds a learned linker:* a model that scores each cross-sample overlap from more
  evidence than its divergence (edit pattern, contig ends, depth profiles across samples,
  composition), in place of D046's calibrated threshold. It starts offline on Oral's real
  assembly with an oracle classifier that bounds what such features can reach, before any
  truth-free training.
- *Dropped, as measured on Oral's real assembly:* a self-supervised contrastive encoder
  (kNN same-genome share 0.882 against v0's 0.899), assembly-graph propagation inside a sample
  (40% of the added bp right), splitting chimeric contigs (2 real genomes at most) and better
  selection (3 genomes in the pool unselected).
- *Deferred:* pretrained composition models (DNABERT-S, GenomeFace, CompleteBin). They are
  trained on reference genomes, so on CAMI II they would be reference-assisted; a real cohort
  is where they can be judged.

**Why.**
- The default loses 51 of Oral's 117 real genomes, mostly in bins that are both mixed with
  other genomes (mostly other species) and incomplete. Cleaning and completing them together
  would add 40 real genomes, but v0's features separate the merged pairs only with true
  labels, and v0's markers miss most of the mixing because real assemblies lose marker genes.
- The linker is precision-limited: raising its tolerance (A = 8 → 12 → 16) adds raw reach but
  lowers clean reach (115 → 112 → 111 genomes) against the oracle's 143. That gap, +28
  reachable genomes, is the largest one a truth-free mechanism can plausibly close.

**Alternatives considered.** The ranking table in E067's note.

**Revisit when** E068's oracle classifier stays near 115 clean reachable genomes (then the
features hold nothing more and cleaning mixed bins is next), or when a real cohort makes
reference-assisted composition models comparable.

## D046 — 2026-12-17: the pooled pass links with a calibrated tolerance; real assemblies join the decision suite (E066)

**Decision.**
- *E066 keeps under its pre-registered rule.* `configs/default.yaml` becomes
  `configs/e066.yaml`: D045's configuration with `pooled_tolerance: 8`.
  - *Oral's real assembly (design):* 73 NC against exact linking's 60 (D043 60),
    won 13, lost 0; purity 0.8354 → 0.8484; real NC 59 → 66.
  - *Marine's real assembly (holdout, scored once):* 88 against D043's 55, won 33,
    lost 0; purity 0.9046 → 0.9048; real NC 55 → 77. Exact linking's pass did not
    finish in 4.4 hours, and D043 stands in for it.
  - *The gold-standard suite stays at 742 by construction:* the calibrated
    tolerance is 0 on every gold-standard site, so the linker is D045's there.
  - *The pass gets faster:* 18 minutes against exact linking's 46 on Oral.
  - *SemiBin2 on Oral's real assembly:* 41 NC, against 73.
- *What it does.* Overlaps between contigs of different samples are found from
  several 31-mer seeds near each contig end and verified by banded alignment,
  allowing a mismatch rate up to ε and forgiving 10 bases at each end. Contigs of
  the end's own sample only vote in the ambiguity test, and links are made across
  samples only. ε = A × the 10th percentile of the divergence of cross-sample
  containments among 20,000 random contigs, so it is computed from each run's own
  data (0 on error-free contigs, 0.7–1.0% on CAMI II's real assemblies).
- *D045's gain needs error-free contigs.* On real contigs exact linking gains 0 NC
  on Oral and reaches 4 (Oral) and 7 (marine) more genome copies than no linking.
- *The decision suite gains a real-assembly tier.* `cami2-oral-megahit` (design)
  and `cami2-marine-megahit` (holdout), MEGAHIT per sample with truth by alignment
  to the gold standard. A config is promoted only if it wins on both tiers: the
  gold-standard sites (GI, Oral, marine) and the real-assembly sites.

**Why.**
- Gold-standard contigs overstate reachable genomes three- to fourfold: the same
  reads and genomes give D043 60 NC on Oral's real assembly against 244, and a
  mechanism can win on one tier and do nothing on the other.
- Two contigs of one genome from two samples differ at about 2% of their bases on
  CAMI II, and their errors are independent, so exact overlaps are rare (under one
  in ten) and a linker must tolerate errors to work at all.
- A fixed tolerance would merge the gold-standard sites' strains and would not
  transfer to cleaner reads; the per-run percentile fits both.

**Alternatives considered.**
- *Exact linking (D045) on real contigs:* 0 NC on Oral.
- *The own-sample rule as designed (sample rules):* 60 NC against 63 at A = 3. On
  real assemblies it fires at graph branch points (88% of blocked ends).
- *Quality-trimming the reads:* removed 29% of the bases and still left 1.6%
  differences.
- *A real co-assembly and SemiBin2 on marine:* dropped on cost; they compare
  assembly strategies, or repeat what Oral shows.

**Revisit when** a real cohort or cleaner reads are tested (the tolerance may fall
back to exact linking where 10% of containments are exact), or when a linker uses
abundance as well as sequence: an oracle that trusts every same-genome overlap would
make 143 and 153 genomes reachable on the two real sites, against 99 and 77 without
linking.

## D045 — 2026-12-12: the pooled pass over cross-sample pieces joins v0's default; contigs under 500 bp are dropped as a target (E065)

**Decision.**
- *E065 keeps under its pre-registered rule.* `configs/default.yaml` becomes
  `configs/e065.yaml`: D043's configuration with `pooled: joint`.
  - *The suite:* 742 NC against D043's 595 (+147): GI 190 (+2), Oral 253
    (+9), marine 299 (+136). No genome is lost on any of the three.
  - *Purity:* −0.0002 (GI), −0.0044 (Oral), +0.0091 (marine).
  - *Marine was the holdout,* scored once after the choice was frozen. But its
    truth had shown that perfect linking would help there, so it was a
    holdout for the settings, not for the idea.
  - *Skin, apart:* 219 against 217 (+2, none lost), purity −0.0038.
  - *End-to-end runs confirm every count* on all four sites (E065's note).
  - *Real NC genomes* (a copy 90% sequenced): 627 against 595 on the suite.
- *What it does.* The contigs of all samples are merged into pieces along
  unambiguous exact overlaps (`binner.link`), a virtual co-assembly. v0 runs
  once more on the pieces. Per sample, a pooled bin is added where the
  sample's own graph found nothing, and replaces the bins it overlaps if its
  marker quality and size are at least theirs (`binner.pooled`).
- *Contigs under 500 bp are no longer a target in their own right.* Genomes
  that need them were never 90% sequenced in any one sample (0 of 552 on the
  human sites, 9 of marine's 544). They count in the benchmark because AMBER
  sizes a genome by its assembled bp. Only pooling the samples makes them
  real.
- *Every NC gain is reported with a "real" count:* genomes whose recovered
  copy, or whose recovered copies together, hold 90% of the whole genome.
- *The linker is numba, not Rust.* A Rust prototype came first, and the
  compiled Python module gives the same pieces on GI's 2 Gbp. It links
  marine's 18 million contigs in under 7 minutes, and the product keeps one
  toolchain.

**Why.**
- *Inside one sample the signal is missing,* not badly used. With perfect
  labels on every neighbour, contigs under 500 bp would add 10 NC on GI and
  12 on Oral, 5 of them real.
- *Other samples hold the missing evidence.* Coverage breaks a genome at
  different random places in each sample. Perfect linking raises marine's
  reachable genomes from 172 to 417.
- *Overlaps are independent of depth and composition,* so they reach genomes
  that no feature, learned or not, could group.
- *Joining beats either side alone.* The virtual co-assembly alone gives 170
  (GI) and 211 (Oral): above SemiBin2, below the per-sample graphs, which
  separate strains better.

**Alternatives considered.**
- *v0's graph from 500 bp (G500):* +3 on GI (won 7, lost 4) but −5 on Oral
  (won 2, lost 7). It was left out before Oral's result was in, on cost: it
  multiplies the graph time by three to four, 9–10 hours on marine.
- *A second per-sample pass over the contigs left unbinned, without links:*
  nothing on GI.
- *Filling gaps only:* 189 and 250, against 190 and 253 joined.
- *A learned fragment encoder:* not run. Its inputs would be the same depth
  and composition whose perfect use fails (and E059).
- *Longer k-mers in the genome models:* no gain from 500 bp up.
- *Co-assembling the reads:* the standard way to reach shallow genomes. It
  costs far more than linking contigs, merges strains, and needs the reads.
  It is the comparison to make on real data.

**Caveats.**
- *Marine's gain is a best case.* CAMI's gold-standard contigs have no errors,
  every sample holds the same strains, and a contig exists from 1x. In
  simulation, one wrong base per 10 kb still leaves 8 kb pieces, but one per
  kb leaves almost no gain.
- The pass needs several samples that share genomes. With one sample, or
  samples that share nothing, it changes nothing and costs its run time.
- Pooled bins lower purity slightly on Oral (−0.0044) and Skin (−0.0038): a
  few mix strains.
- The pass adds half to four fifths of the run time (marine: 73 minutes on
  top of 132).

**Revisit** with real assemblies: error-tolerant linking comes next (E066).

## D044 — 2026-12-11: CAMI II marine replaces Skin in the decision suite; the default stands; fragmented genomes come next (E064)

**Decision.**
- *`cami2-marine` is a dev site, and the decision suite becomes GI and
  Oral (design) with marine (holdout).*
  - Skin keeps `role: dev`, outside the suite, for confirming
    strain-related mechanisms.
  - Suite totals: the default gives 595 NC (188 + 244 + 163), SemiBin2 431
    and perfect bins 1,798. Skin, reported apart, gives 217 against 142.
  - *This revises E064's pre-registered Q4 rule after the results, at the
    owner's request.* As written, the rule kept all four sites.
  - *Why the revision:*
    - Four dev sites are too demanding for what the human sites add.
    - The rule measured overlap by genome id, but CAMI renames genomes per
      site: by sequence, 313 of Skin's 610 genomes are Oral's (51%), and
      48% of the species are shared.
    - A holdout's job is to differ, and marine (2–7% shared species) checks
      over-tuning far more independently than Skin.
  - *Skin rather than GI:* Oral and Skin are the redundant pair. Oral holds
    the most strains, twins and fragmented genomes, and GI is the cheapest
    site, with near-identical twins.
- *E063's default (D043) stays the default.*
  - It beats SemiBin2 on marine: 163 against 122 NC (ratio 1.34; 199
    against 139 at ≥ 2 kb), with purity 0.977 against 0.962.
  - Marine was a pure holdout for every M3 mechanism, and none failed
    there:
    - S4 is neutral (0 NC, purity +0.0017);
    - recruitment (D041) transfers (+8);
    - union fusion with E063's gate is neutral (+1);
    - the learned recruiter transfers (+9).
  - The whole M3 recruitment stack gains +18 on marine (145 to 163), and
    purity falls by 0.004.
  - *D042 stands.* On marine the two-hidden-layer network gives 160 NC
    against the linear softmax's 163 (precision 0.893 against 0.866) at the
    frozen rule.
- *M3's milestone run is not next* (the owner, 2026-12-11). Work continues
  on recovering NC genomes.
- *Next: fragmented genomes,* chosen by E064's pre-registered Q3 order.
  - They are the largest loss class on all four sites together: 1,096
    missed genomes need contigs under 500 bp to reach 90% (GI 36, Oral 346,
    Skin 170, marine 544).
  - 148 more are reachable only from 500 bp.
  - Their measured recruitment ceiling into existing bins is +16 NC below
    500 bp and +33 from 500 bp to 1 kb. Most of these genomes have no bin
    at all.
  - E065 first measures whether short contigs carry a separable signal (a
    truth-label oracle), then builds bins from them.

**Why.**
- *Marine stresses v0 differently from the human sites.*
  - Half its bp sit in contigs under 1 kb, and 343 genomes have a mean
    abundance below 0.01% (none of them recovered).
  - Its losses are fragmentation, not strains. v0 recovers 163 of the 184
    genomes that contigs ≥ 1 kb make reachable, and loses no twin.
  - The recruiter's wrong bp come mostly from distant genomes without a
    bin, not from strains.
- *E064's question needed new data,* and the answer is in: M3's mechanisms
  hold off the human sites. The weak point is the floor of what v0 sees,
  1 kb in the graph and 500 bp in recruitment.

**Alternatives considered.**
- *Keeping all four sites* (the rule as first written): about a third
  more work per experiment for a site half of whose genomes Oral already
  has.
- *Dropping GI instead:* it shares little with the other sites, costs
  least, and carries the near-identical-twin case.
- *Keeping Skin as the holdout and designing on marine:* marine is the
  stronger test of transfer, and GI and Oral have 382 fragmented genomes to
  design on.
- *Plant-associated instead of marine:* larger (115 GB), with host DNA and
  fungi. It stays a later option.
- *The next-largest classes:*
  - short-contig (136 over four sites), contaminated (95) and twins (60);
  - remaining recruitment from 500 bp into existing bins (+86 ceiling over
    four sites, partly the same genomes).

**Caveats.**
- CAMI's gold-standard assemblies keep every read-covered fragment, from
  150 bp. A real assembler would not assemble much of a genome at 1–3×
  coverage, so the sub-500 bp class is partly a property of the benchmark.
  Real data with CheckM2 should check any gain.
- Marine costs about 2.5 times Oral per v0 run (1.8–2 hours on 16 vCPUs).
- Without Skin in the suite, strain-merge failures (which Skin caught in
  E062) are watched only on Oral and GI. Confirm strain-related
  mechanisms on Skin before promotion.

**Revisit** after E065, and when a real-data dev site is added.

## D043 — 2026-12-10: strain-aware fusion and the learned recruiter join v0's default (E063)

**Decision.**
- E063 keeps under its pre-registered rule. `configs/default.yaml` becomes
  E063's configuration (`configs/e063.yaml`): D041's, with
  `recruit_fusion: union` and `recruit: learned`.
  - *Offline:* 649 NC over the three dev sites against D041's 632 (GI 188,
    Oral 244, Skin 217; 694 at ≥ 2 kb), with purity up on every site
    (0.9815, 0.9570, 0.9613).
  - *End to end:* logged runs on the Mac reproduce it (E063's note).
- The learned recruiter replaces the likelihood recruiter's decision. It
  beats the same configuration with R1 by +9 (+1, +5, +3; the rule asked
  ≥ 5), with purity level. The likelihood recruiter stays as its gate and as
  the fusion test, and `recruit: likelihood` stays available.
- AGENTS.md's promotion rule holds: it wins NC overall and every site
  gains.

**Why.**
- *Fusion was wrong in both directions.* It refused 14–25 Mb of genuine
  pieces per design site over one shared marker family, and on Skin it
  merged about 7 Mb of other strains that plain depth could not separate.
  Fusion by recruitment, with the EM depth deciding E062's remaining
  pairs, raises the precision of the added bp to 0.90–0.95, from
  0.66–0.87.
- *A discriminative classifier of the run's own bins chooses better than
  the generative models,* once those models can veto. Its gain needs no
  network depth (D042).

**Alternatives considered.**
- *The non-learned E063 configuration* (union fusion, R1 with a 4-mer
  gate): +8, and simpler, but 9 NC behind.
- *Grouped calibration by depth support:* −1 to −2 on the design sites.
- *E062's network in PyTorch:* the same NC, worse calibration, 4–5 times the
  training time and a framework in `src` (D042).

**Caveats.**
- Every setting was chosen on three human CAMI II sites; Skin was the only
  holdout.
- The learned recruiter trains per run: 2–8 min on GI and Skin on the Mac,
  about 30 on Oral while it swapped.
- Fusion by recruitment is relative. A genome represented only by one
  background component goes to the bin that explains most of it, if one
  does.

**Revisit** on a more diverse dev site (plan.md target 8), where depth and
composition behave differently, and at M3's milestone run.

## D042 — 2026-12-10: the learned recruiter enters v0 as a numpy softmax regression; PyTorch stays out of `src`

**Decision.**
- E063's learned recruiter, if it keeps, goes into `src/binner` as
  `recruit: learned` (`binner/learned.py`): one softmax regression per
  sample, trained in numpy by minibatch AdamW on v0's own components with
  dynamic fragment views. The likelihood recruiter's agreement and depth
  typicality tests gate it, and held-out bins calibrate it.
- No PyTorch dependency, optional or not. D038's rule holds: the `ml`
  environment stays for experiment scripts.
- This decides the form only. Whether the learned recruiter joins the
  default is E063's verdict, by its pre-registered rule (≥ 5 NC over the
  likelihood recruiter on the three dev sites, Skin scored once).

**Why.**
- *The gain does not need depth.* E063's ablation trained one linear layer
  on the same inputs, fragment views, folds and gates. It matched E062's
  two-hidden-layer network at the frozen rule on both design sites (GI 188
  and Oral 244 for both), and was better calibrated. Without gates the
  network accepted nothing on Oral at α ≤ 0.05, while the linear model
  recruited.
- *A linear softmax over one sample's components decomposes by sample.*
  Each sample's model has about 170 classes, so it trains in minutes on a
  CPU: 3.4 min on GI for five models, against the network's 14.
- *One code path, no framework.* `src` keeps numpy, scipy and numba. A
  framework would add hundreds of MB, an extra solve on Intel Macs (conda-forge
  only) and a second way to compute the same thing.

**Alternatives considered.**
- *PyTorch as an optional dependency.* It would reproduce E062's network
  exactly, but the network adds nothing over the linear model and costs
  calibration and 4–5 times the training time.
- *Train in PyTorch, port inference to numpy.* It does not fit: the model is
  trained per run, on that run's own bins.
- *A numpy port of the network* (manual back-propagation through LayerNorm
  and GELU): more code to verify, for no measured gain.

**Revisit** if a deeper model gains on a dev site where depth matters more:
real data, whose depth is noisier, or a more diverse site. The ablation then
needs repeating there.

## D041 — 2026-12-10: v0 recruits after selection (fusion and a likelihood recruiter) with E061's S4 tie-break; promoted to the default

**Decision.**
- E062 keeps under its pre-registered rule: S4, then fusion, then the
  likelihood recruiter.
  - *Offline:* +29 NC over the three dev sites (603 → 632: GI 175 → 182,
    Oral 225 → 237, Skin 203 → 213; 669 → 690 at ≥ 2 kb), with bp-weighted
    purity down 0.002, 0.002 and 0.0049.
  - *End to end:* logged runs on the Mac reproduce it (E062's note).
- `configs/default.yaml` becomes E062's configuration (`configs/e062.yaml`):
  - `dastool_tie_break: misfit`;
  - `recruit: likelihood` from 500 bp, α = 0.02, τ = 0.25, all depth
    columns;
  - fusion `d0`, with plain-depth shape ≤ 0.5 and 4-mer JSD ≤ 0.002.

  AGENTS.md's promotion rule holds: it wins NC overall, and every site
  gains.
- S4 joins (D040's condition): with recruitment it beats recruitment alone
  on every site (+2, +2, +3).
- The learned recruiter (R2) does not join yet. It passes its own NC
  margin over the likelihood recruiter (+9 over three sites: +1, +3, +5,
  the holdout Skin included). But it costs purity (Skin −0.0074 without S4)
  and needs PyTorch, which D038 kept out of `src`. It is E063's subject.

**Why.**
- *The headroom was real and reachable.* Perfect recruitment would add
  +108 NC under `sam`. The default now takes 29 of it.
- *A recruiter must be able to say "none".* Unbinned contigs whose genome
  has no bin outnumber the recruitable ones 2–7 to 1, mostly strains. E059's
  distance recruiter has no "none" and fails the purity guard on Oral and
  Skin under `sam` too. Background components and leave-one-bin-out
  calibration turn the margin into a false-accept rate. Contigs of
  500–999 bp are then recruited at 86–98% precision.
- *Fusion is the larger lever for long contigs.* Most recruitable bp
  ≥ 5 kb sat inside non-selected candidates of the same genome, and
  merging them gives GI +5 of its +7.

**Alternatives considered.**
- *R1 without S4:* +22, but Skin's purity falls 0.0062, outside the guard.
- *Looser settings* (α = 0.05, or the `d1das` marker rule for fusion): at
  most one more NC per design site, for Oral purity −0.006 to −0.007.
- *Cross-assembly anchors:* they cannot separate strains (Oral: four times
  more anchored bp from genomes without a bin than recruitable bp).
- *v0's graph from 500 bp:* not tested. Recruitment already takes the short
  contigs at high precision without touching the graph.

**Caveats.**
- Skin's purity margin is 0.0001.
- On Skin, fusion merges markerless strain components (7 Mb wrong).
- Calibration is site-wide, so strain pairs set every bin's margin.

**Revisit** in E063 (the learned recruiter with S4, strain-aware fusion,
per-bin calibration); on real data, whose depth is noisier; and at M3's
milestone run, where the test sites are scored.

## D040 — 2026-12-09: selection and candidate surgery stay as they are; the pool is limited by the features, and recruitment of short contigs comes next

**Decision.**
- E061 ends with *change*: its best truth-free variant gains +7 NC over the
  three dev sites (C1 in TNF + S4; GI 0, Oral +2, Skin +5), below its +12
  keep bar. Nothing enters `src/binner`, and the default config is
  unchanged.
- S4 (DAS Tool with exact marker ties going to the lower misfit in v0's
  kNN graph) stays a measured candidate. It gains on every site (+5),
  raises purity on every site, and held on Skin, which was not used to
  design it. It joins `src` only together with a later change to
  selection or bins, measured end to end.
- The next experiment is E062: recruitment of short contigs into finished
  bins under the `sam` depth, with a likelihood test per bin (reads per
  sample and 4-mer composition) instead of a distance.

**Why.**
- *Selection is near its truth-free limit.* What it still loses are exact
  ties between versions of one genome, which markers cannot rank. The
  graph ranks them only where the foreign contigs are another species.
  Ranking marker-estimated NC candidates first, greedily or by a global
  integer program, loses on Skin: marker estimates are too noisy at the NC
  thresholds.
- *Cleaning is limited by the features.* Truth-cleaned candidates would
  add +91, but even true labels let v0's features separate only a quarter
  (Oral) or a tenth (Skin) of the contaminated mixtures. Splits,
  recursive Leiden and purification cannot do better.
- *Recruitment has the largest measured headroom* (E059: +69 NC from
  unbinned contigs ≥ 1 kb, +100 from 500 bp). Short-contig genomes are the
  largest loss class under `sam` (137 of 352). E059's recruiter failed on
  strains, and the `sam` depth has since lowered strain neighbours (E060;
  D038's first condition).

**Alternatives considered.**
- *Promote S4 now.* It meets AGENTS.md's promotion rule (wins overall, no
  site loses), but not E061's pre-registered +12. The rule stands.
- *Read-pair links as new evidence.* They are absent on CAMI's
  gold-standard assemblies (0.01–0.04% of pairs, mostly across genomes).
  Revisit them on real assemblies.
- *A better representation for Skin's species blobs.* E059 found no
  learned metric of these inputs better than raw features, and the
  taxonomy mode already reaches those genomes (Skin 232 NC).

**Revisit** when a change to bins enters `src` (bundle S4 with it), or on
real data, where read pairs and assembly graphs link contigs.

## D039 — 2026-12-09: `binner depth`, from stock strobealign's SAM with ties by alignment score, is the product's depth step; its depth keeps on Gastrointestinal and Oral

**Decision.**
- E060 keeps under its rule, revised to two sites before any Oral run.
  The `sam` depth gives H3₂ = +18 against E058's working depth (GI 175 →
  175, Oral 207 → 225; 382 → 400). It has two columns per sample: the 1/n
  split and the per-assembly EM, both over placements tied by alignment
  score. `card+sam-em` (the card's `--aemb` column plus the SAM route's EM)
  gives +14.
- `binner depth` qualifies as the product's depth step (400 ≥ 377 on the
  two sites; neither site below D032). The branch merges into `main`.
  M3's milestone job makes the test sites' depth with it, in the `sam`
  layout (20 columns for ten samples):
  `strobealign -p -U -N -1 --st 1.0 -M 200 | binner depth sample`, then
  `binner depth merge`.
- *The working depth.* `sam` becomes the working depth on the multi-split
  dev sites once Skin is checked, because a depth that replaces the working
  one must hold on the whole dev suite (AGENTS.md's promotion rule).
  Running Skin is the owner's decision. Until then, D037's depth stays the
  three-site reference (580 NC). The GI and Oral tables are in the bucket
  (`binner/runs/E060/<site>/depth-sam.tsv.gz`).
  - *Update 2026-12-09, after E060's job 4:* Skin gives 203 NC against
    198 (rule: at least 195). **`sam` is the working depth on all three
    dev sites: 603 NC, H3 = +23 against 580** (669 at ≥ 2 kb). The three
    cards name `files.depth_sam`. Pass it with `binbench run --depth
    data/<site>/depth-sam.tsv.gz`.
- Upstream depth work stops here for now (the owner, 2026-12-08). The next
  experiments improve the binning tool itself.

**Why.**
- *Ties by alignment score separate strains where strains differ.* On
  Oral, whose missed twins share a median 82% of their 31-mers (E057),
  strain neighbours fall by 9% and the other wrong neighbours by 20%; v0
  gains 18 NC, 17 at ≥ 2 kb, 17 MQ and 39 NC pairs, at equal purity. On
  Gastrointestinal (99.5% shared), nothing changes: there is little
  for an alignment score to tell apart.
- *Both columns gain.* Oral gains +13 from the SAM route's EM column alone
  (`card+sam-em`), and +5 more when the SAM route's plain column replaces
  the card's as well. So the value is in the alignment-score ties, not in
  the EM.
- *It needs one stock mapping.* `sam` takes both columns from one
  strobealign run; `card+sam-em` would need a second, `--aemb` mapping.

**Alternatives.**
- *The patched `--aemb` (E057):* it maps 3–8× faster, but its ties are
  chain-score ties: E058's working depth, 207 on Oral against 225. It
  would also need a patched mapper. An upstream pull request to
  strobealign would not bring the alignment-score ties, so the owner put it
  off (2026-12-08).
- *Keep the card's depth for the headline (D037's fallback):* 18 NC fewer
  on Oral.
- *`-M 100` everywhere:* Skin's slice showed it truncates 6.6% of pairs'
  tie sets; `-M 200` keeps that under 0.1%.

**Cost.** The SAM route maps 3–8× slower than `--aemb`: 53 minutes for
Gastrointestinal, 1 hour 51 minutes for Oral, and about 3.9 hours for Skin
on 32 vCPUs. The mapper's alignment of every tied placement is the cost;
`binner depth` adds 5–24%.

**Revisit** when Skin is mapped; on real data, whose many samples make
mapping the dominant cost; and if strobealign gains a fast way to report
alignment-score ties.

## D038 — 2026-12-07: no learned representation in v0 for now; raw features fail between strains, so the depth step comes next

**Decision.**
- E059 fails its pre-registered step-3 rule (drop). No supervised
  metric of v0's inputs beats raw features on held-out species, on
  Gastrointestinal or Skin, and Oral's richest model agrees. So the
  self-supervised encoder (step 4) and its cloud time do not run. The inputs are 4-mers (optionally 3- and
  5-mers), the working depth and length.
- v0 keeps z-scored log TNF plus 4× log depth. M2's rule stands: a
  learned representation enters only if it beats raw features on the kNN
  diagnostic.
- M3's next experiment is E058's planned truth-free depth step, with ties
  by alignment score. 70–86% of raw features' wrong neighbours are another
  strain of the same species, and depth is the only input that can
  separate them.
- The `ml` pixi environment (CPU PyTorch 2.13, its own solve group) stays
  for experiment scripts. `src/binner` gains no PyTorch dependency.
- Deep learning re-enters when one of these holds:
  1. a strain-aware depth lowers the strain share of wrong neighbours, so
     that non-strain errors matter more;
  2. a recruitment step needs a learned classifier (recruitment's ceiling
     is +69 NC from unbinned contigs ≥ 1 kb, but recruiting to the nearest
     bin centre has 9–42% precision);
  3. real data, whose depth is noisier than CAMI's.

**Why.**
- *The errors are strains.* Of raw features' wrong neighbours, 86% (GI),
  70% (Skin) and 73% (Oral) come from another genome of the same species.
  That holds for E051's short-, mid- and long-contig loss classes too, not
  only for twins.
- *Nothing learned generalises.*
  - Metric learning from scratch loses 0.02–0.06 to raw features on GI.
  - Models started at raw features, trained with a soft-kNN loss (NCA),
    never leave epoch 0 by validation, and gain at most 0.004 at the best
    test epoch. On Skin, training lowers the held-out share at every epoch.
  - Even labels on every genome's contigs ≥ 2.5 kb (the transductive
    ceiling) lower Skin's short-contig share (0.587 → at best 0.571 after
    epoch 0).
- *Label-free TNF denoising does nothing* (+0.001 to +0.003).
- *It saves credits.* Step 4 would have cost cloud hours the remaining
  Free Trial credits are better spent on.

**Alternatives.**
- *Run the COMEBin-style encoder anyway.* Its views teach invariance to
  sub-sampling noise in TNF. But the errors are strains, short contigs
  hold little of the missed bp (3–14%), and the transductive ceiling bounds
  what any encoder of these inputs can do for them.
- *Pretrained reference models (GenomeFace, CompleteBin).* Their training
  genomes are not listed in any source we could read, and CAMI II's
  human-site genomes are largely RefSeq strains. They would be
  reference-assisted, so they could only join the taxonomy mode's
  reporting.
- *Lower v0's contig floor to 500 bp.* +111 genomes become reachable, but
  only with a recruiter that separates strains.

**Revisit** after the depth step (re-run E059's `diagnose.py` on its
depth: does the strain share fall?), before a recruitment experiment, and
on real data.

## D037 — 2026-12-06: per-assembly EM depth keeps beside the card's depth; it is M3's working depth on the multi-split dev sites

**Decision.**
- E058 passes its pre-registered rule (keep). v0 with the card's depth
  plus per-assembly EM depth beside it (20 columns, the same block weight)
  gives H3 = +16 NC: 564 → 580, with Gastrointestinal +7, Oral +5 and Skin
  +4. Per-assembly EM replacing the card's depth gives −2.
- The three multi-split dev cards name the table
  (`files.depth_card_asm_em`, with its provenance). It is M3's working depth
  on these sites: the next experiments there build on it and compare with
  its runs (580 NC).
- `configs/default.yaml` does not change. The cards' `depth`, the headline's
  input, also stays until a truth-free depth step exists that a user can run
  with stock tools (E058's note plans it). M3's milestone headline uses the
  new depth only if that step is in `src/binner` by then and makes the test
  sites' depth in the milestone job. Otherwise the headline keeps the card's
  depth and the per-assembly result is reported beside it.
- The MAM targets keep their depth. A single assembly has no
  cross-assembly ties, so the copy-count signal does not exist there, and
  per-assembly EM on a MAM target is untested.

**Why.**
- The gain holds on every site, and the Mac's exact-input gate predicted it
  before any VM time: beside raised the kNN same-genome share by
  0.027–0.042 per site, while replacing raised it by only 0.003–0.014.
- The signal is genome-level. The card's depth splits a read over every
  assembly's copy, while the per-assembly depth gives each assembly the
  whole read. Their ratio says in how many assemblies a sequence occurs,
  which a genome's contigs share. EM inside each assembly adds a little, and
  on Gastrointestinal it alone separates twins (10 pairs against 1).
- The depth is truth-free and cheap once tied placements are known: about
  1 minute of EM per sample in the standalone Rust tool.

**Alternatives.**
- *Per-assembly EM replacing the card's depth:* −2 NC; the copy-count
  signal is lost.
- *The per-assembly 1/n split beside the card (no EM):* most of the kNN
  gain in the diagnostics, but it was not run in v0, so it is not chosen.
  The product's depth step computes both from the same input; EM costs
  little.
- *Ship E057's patched strobealign:* a fork users would have to build. The
  planned step uses stock strobealign's SAM output with secondary
  alignments instead (E058's note).

**Revisit** when the depth step exists (does it reproduce 580 from stock
tools?), and when a later depth step (ties by alignment score, bin-informed
EM) or a learned representation changes the depth input.

## D036 — 2026-12-06: EM over the multi-split concatenation is dropped; depth stays the lever for twins, competing only inside each assembly

**Decision.**
- E057 fails its pre-registered rule (drop). EM over tied placements on
  the ten-assembly concatenation gives H3 = −20 NC beside the card's depth
  and −85 replacing it. It enters neither the preparation nor `src`.
- Depth stays M3's lever for composition twins. E058 tests EM within each
  sample's assembly (`asm-em`), built from the equivalence classes E057
  saved, on the three dev sites under the same rule.
- The patched strobealign (`experiments/E057-strain-aware-depth/strobealign-em.patch`)
  stays an experiment tool. Its classes file is the input of every next
  variant.

**Why.**
- The truth-calibrated oracle depth gains +41 NC and 71 twin pairs, so the
  drop rule's reading ("depth is not the lever") does not hold.
- EM failed as an estimator: the concatenation holds a copy of each
  sequence in every assembly that assembled it (49–91% of mapped bases tie
  across assemblies), and EM shifts reads between such copies, scattering
  each genome's contigs.
- On Gastrointestinal, per-assembly EM separates 10 of 19 missed twin
  pairs (card 1, oracle 17) and improves the kNN same-genome share. In v0 on Gastrointestinal (a Mac run) it gives +1 NC
  (oracle +14). Oral, with 106 of the 167 twin pairs, decides.

**Alternatives.**
- *MAPQ-unique depth:* unusable on the concatenation (every copy is
  multi-mapped), and MAM's per-target mapping cross-maps onto relatives
  (E057, D4).
- *Identity filter:* nothing to filter; every genome present is assembled
  (E057, D2).
- *Ties by alignment score, bin-informed EM, a non-redundant pan-assembly:*
  later steps toward the oracle, after E058.

**Revisit** if E058 drops too. Then the twins need sequence-level signals
(read-pair links, a learned representation).

## D035 — 2026-12-05: the taxonomy mode holds on every dev site; it is v0's reference-assisted configuration and joins M3's milestone run

**Decision.**
- E056 passes its pre-registered rule (keep).
  `configs/e055-taxonomy.yaml` (digest `7be186b74c51`, unchanged) is v0's
  reference-assisted configuration on the dev suite. Every dev card now
  names its taxa file.
- At M3's milestone run, the mode also runs on the test sites (Metabuli on
  Airways and Urogenital in the same job, about $4). It is reported beside
  the reference-free headline and compared only with reference-assisted
  tools (TaxVAMB).
- `src/binner` does not change. Genus candidates beside species ones (the
  best exploratory variant, +12 NC over the three dev sites, gaining on each) get their own experiment
  before they enter `src`.

**Why.**
- On the two sites whose labels were never inspected, the mode gains +13 NC
  on Gastrointestinal (168 → 181) and +9 on Oral (202 → 211). H2 = +22,
  against the keep threshold of 9, and no site loses. At ≥ 2 kb they gain
  +12 each.
- Over the three dev sites, the mode gives 624 NC on all contigs against the
  reference-free 564, and 702 against 631 at ≥ 2 kb.
- The labels are 97.2–97.9% consistent with the truth on every site, so
  E055's choice on Skin did not depend on Skin's labels. Each site reaches
  48–62% of the oracle's gain.

**Alternatives.**
- *Make the mode the default:* no. The headline stays reference-free
  (D033), because GTDB holds these genomes or close relatives (median
  species score 0.93–0.98).
- *Tune the mode further on dev labels* (floors, genus): exploratory only,
  as E056's note says.

**Revisit** once real samples with novel genomes are tested, or when a
reference-free mechanism recovers the same genomes.

## D034 — 2026-12-05: v0 gets a reference-assisted taxonomy mode: species candidates from Metabuli with GTDB R226, off by default

**Decision.**
- `src/binner` gains the taxonomy mode (E055):
  - the config key `taxonomy_candidates` (default false, so v0 stays
    reference-free);
  - a taxa file (`binner run --taxonomy`; for `binbench run`, the card's
    `taxonomy` file), whose contract is in architecture.md;
  - `binner taxa --metabuli`, which writes the taxa file from Metabuli's
    classification with Metabuli's long-read precision floors.
- The mode adds one candidate per species and sample to the pool that DAS
  Tool selects from. It changes nothing else.
- `configs/e055-taxonomy.yaml` is the default plus the mode. It never
  becomes `configs/default.yaml`. Its numbers are reported apart from the
  headline, `binbench table` marks them "(reference-assisted)", and they
  are compared only with reference-assisted tools (D033).
- The classifier is Metabuli 1.2.0 with GTDB R226 species representatives,
  the owner's choice. The database lives on a temporary VM disk for each
  classification job and is never kept in the bucket. Each site's
  classification and taxa file are kept as dataset-derived inputs.
- Graph cannot-links, label splits and kNN label propagation are not
  built.

**Why.**
- On Skin, species candidates from Metabuli's labels gave 232 NC against
  194 (+38), and 267 against 220 at ≥ 2 kb. That passed E055's rule (+18).
  It is about half the oracle's +79 for the same use.
- With real labels, the candidates beat every other use. Cannot-links gave
  +25: wrong labels cut 6.2% of the kNN edges inside genomes. A wrong
  candidate costs little, because selection drops it on marker score.
- The logged run `20261205T052636Z-07e846` reproduces the offline result
  exactly (232 NC, 267 at ≥ 2 kb). The mode adds 33 s to a 15-minute run;
  its real cost is Metabuli's classification (about 1.5 h per site on 32
  vCPUs, database fetch included).

**Alternatives.**
- *Cannot-links (E054's robust use with perfect labels):* +25 with real
  labels. The draft is commit `3960589` on `exp/E055-taxonomy-mode`.
- *Genus labels:* at most +16, little to give.
- *A RefSeq database:* rejected in D033 (it returns CAMI's own strain
  taxids).

**Revisit** if E056 (Gastrointestinal and Oral, labels not inspected) gains
far less than Skin, or once real samples with novel genomes are tested,
where fewer contigs get a species.

## D033 — 2026-12-04: taxonomy enters M3 as a reference-assisted mode, reported apart from v0's headline

**Decision.**
- E054's taxonomy headroom passes its rule (keep). M3 builds a taxonomy
  mode for v0, in this order:
  1. a real classifier's labels on one dev site (Skin), checked against the
     truth;
  2. the uses that work with perfect labels (graph cannot-links, label
     candidates, splits), plus label propagation to short contigs;
  3. a config key whose default keeps v0 reference-free.
- **The mode is reference-assisted.** Its numbers are reported separately
  and compared only with reference-assisted tools (TaxVAMB). v0's headline
  stays reference-free.
- **Databases:**
  - prefer a GTDB species-representative database, which returns species,
    not CAMI's own strain taxids;
  - the database choice and its cost stay the owner's decision;
  - any database's overlap with the CAMI II genomes is recorded as a
    limitation.

**Why.**
- With perfect labels from the truth (dev only):
  - species on contigs ≥ 2 kb: +63 NC (564 → 627, +11%), with every site
    gaining (Skin +34);
  - genus on contigs ≥ 2 kb: +26;
  - species on every contig: +116.
  - At ≥ 2 kb, Skin would go from 220 to 288 (TaxVAMB, published: 247).
- The genome's own NCBI taxid, which RefSeq-based classifiers can return on
  CAMI II, gives +245. That is the reference-overlap leak to keep out of
  any headline.

**Alternatives.**
- *Drop taxonomy and go to representation first:* rejected by the
  pre-registered rule. But twins (160 of 167 are same-species strains)
  need a strain-aware signal that taxonomy cannot give, so representation
  work stays in M3.
- *RefSeq-based classifiers (Kraken2 Standard, Metabuli
  `refseq_standard`):* smaller (about 110 GB), but they return CAMI's
  strain taxids. Use them only to show the leak.

**Revisit** if the real classifier's species labels on Skin are far less
accurate than the oracle's, or if the owner prefers to stay reference-free.

## D032 — 2026-12-04: tolerant long-contig cannot-links join the default; cluster-and-split is deleted

**Decision.**
- `configs/default.yaml` becomes `configs/e053.yaml` (digest
  `60372490793e`): the D030 default plus a second set of long-contig groups
  whose marker cannot-links tolerate up to 4 families carried by two or
  more contigs of a group (`long_groups_tolerances: [0, 4]`). The strict
  groups stay beside them.
- Cluster-and-split is deleted from `src/binner` (`multisplit` is `off` or
  `split-and-cluster`), with `configs/e051-cs.yaml`.

**Why.**
- E053's rules were written before measuring. Tolerant groups at t = 4,
  added beside the strict ones, gain 21 NC on the multi-split dev sites
  (564 against 543), raise fragment-required NC (393 against 367) and NC
  at ≥ 2 kb (631 against 611), and lose on no site. The MAM targets give
  114 against 113. A Spot VM job reproduced the offline numbers exactly at
  no runtime cost.
- On top of the tolerant groups, CS candidates add 3–4 NC (the rule asked
  for 6). On Oral their graph alone takes 15.5 minutes, over the
  15-minute budget, and all 96 Leiden runs add 102 minutes to SC's 30.
  E051 kept CS only for a combined pool.

**Alternatives.**
- *Replace the strict groups:* 563 at t = 4; it loses up to 7 of the strict
  groups' selected pairs.
- *Other tolerances:* t = 1 and 2 gain 15–16, 5% of the group's families
  gains 20.
- *Keep CS for its 3–4 genomes:* not worth 3.4× v0's runtime on the
  largest site; Git and the E051 and E053 notes keep it.

**Revisit** if a later representation makes CS's single graph cheap (for
example approximate kNN), or if an order-free grouping replaces single
linkage.

## D031 — 2026-12-04: M2 closes on the test sites; M3 opens with E051's targets and the taxonomy question

**Decision.**
- **M2 is closed.** v0 (`configs/default.yaml`, D030) keeps its lead over
  tier 1 on the sealed test sites Airways and Urogenital (E052). Its
  numbers there are the references for later milestones: v0 250 NC on all
  contigs / 299 at ≥ 2 kb; SemiBin2 216 / 228; VAMB 183 / 218; MetaBAT2
  156 / 167; ceiling 1,043 / 594.
- **M3 opens** (plan.md) with E051's dev targets in order: a combined SC +
  CS pool, cannot-links that tolerate a few duplicated marker families,
  then composition twins and short contigs. **Taxonomy** is an explicit M3
  question, first as a dev-only headroom diagnostic.
- **The test sites stay sealed** until M3's milestone run. Their roles do
  not change, because no design was chosen from them.

**Why.**
- E052's rule, written before the run: the lead holds if v0's summed NC on
  all contigs is above SemiBin2's and fragment-required is at least
  SemiBin2's. v0 recovers 250 against 216 (116%, above the 110% line;
  dev 120%) and 147 against 136. Every sanity check passed, and our
  baselines land within 5–10% of their published numbers on these sites.
- The M3 targets come from E051's dev diagnostics. They do not come from
  the test numbers, which were read only as aggregates.
- Taxonomy is the largest gap to the best published numbers: TaxVAMB
  reports 238 on Airways at ≥ 2 kb against v0's 163, and 247 on Skin (dev)
  against 212. Its gain over the best tool without taxonomy is 9–64% per
  site. dl_binner's taxonomy post-processing gained almost nothing
  (E035–E040), so the open question is labels inside clustering.

**Alternatives.**
- *Taxonomy first:* the largest published effect, but it needs a 100–170
  GB reference index and has a reference-overlap caveat on CAMI II. E051's
  pool targets are cheap, measured and independent of it, so they go
  first, and a dev diagnostic sizes taxonomy's headroom before any index is
  built.
- *A second test-site run now* (seeds, or v0 with SC + CS): no. It would
  spend sealed-set accesses without a new major version.

**Revisit** when the taxonomy headroom diagnostic is in, or when a dev
change gains more than about 5% NC.

## D030 — 2026-12-03: v0 bins multi-split data split-and-cluster; v0 is ready for M2's milestone run

**Decision.**
- **`configs/default.yaml` is E051's split-and-cluster config**
  (`configs/e051-sc.yaml`): D029's default plus `multisplit:
  split-and-cluster`. On a multi-split input (`binner run --separator`;
  `binbench run` passes the card's `split_separator`) features are z-scored
  over all samples, then each sample gets its own kNN graph, Leiden grid,
  seed contigs, long-contig groups and DAS Tool selection. On single-sample
  inputs it bins exactly as before.
- **Fixed Leiden seeds stay.** Without them v0 had 544 NC against 543.
- **`cluster-and-split` stays as an option, not the default.** It tied on
  distinct genomes, but its pool complements SC's (see Why). It must run
  without fixed seeds, which the config enforces.
- **v0 is ready for M2's first milestone run** on the sealed test sites.

**Why.**
- E051's rule, stated before the VM run. SC summed 543 NC on all contigs
  over Oral, Gastrointestinal and Skin (196, 161, 186), against the 406
  needed (90% of SemiBin2's 451); it is 120%. Fragment-required NC is 367
  against SemiBin2's 323. At ≥ 2 kb: 611 against 491.
- CS reached 539 and did not beat SC without seeds (544) by more than 1%;
  CS also costs more: with the marker table cached, Oral took 106 minutes
  against 22 for SC, because one graph over all samples limits the Leiden
  workers by memory.
- v0's purity is 95.7–98.2% against SemiBin2's 80.9–89.6%; its assigned
  fraction is lower (46–79% against 53–86%).
- *Why keep CS as an option:* each architecture recovers 7–11 genomes per
  site that the other misses. DAS Tool on the union of both pools gains
  4–5 genomes per site offline (557 against 543, E051 diagnostics), and CS
  recovers the most genome-sample pairs.

**Alternatives.**
- *CS as the default:* the thesis's niche for it (genomes in few samples)
  did not show as more distinct genomes for v0; it takes 1.6–4.8 times as
  long as SC.
- *Dropping CS from `src/`:* the union result makes it the cheapest measured
  gain on hand. If a combined pool is not adopted, CS is deleted then.
- *Improving v0 before the milestone run:* the gate is met by a wide margin;
  M2's plan closes with the milestone run, and the improvements the
  diagnostics name (combined pool, tolerant cannot-links, short contigs,
  twins) are M3's work.

**Revisit** if the milestone run on Airways and Urogenital puts v0 below
SemiBin2 there, or when a combined SC + CS pool is tested.

## D029 — 2026-12-03: groups of long contigs and the size tie-break join the default; E051 makes v0 multi-split

**Decision.**
- **`configs/default.yaml` is E050's config:** v0 plus groups of long
  contigs (`long_groups_min_bp: 100000`, `binner.groups`) and DAS Tool's
  size tie-break (`dastool_tie_break: size`). `configs/e050.yaml` stays as
  the record of E050's runs.
- **Dropped:** Leiden grids with unit or √length node sizes, and SemiBin2-style
  marker-guided splitting. Neither enters `src/binner`; the prototypes stay in
  E050's folder.
- **Config digests:** keys added to a method after its first logged runs
  leave the digest unchanged at their default (`ADDED_KEYS`), so logged
  runs keep their digest.
- **E051 makes v0 run on the multi-split dev sites:** per-sample candidates
  for marker scoring and selection, then a Spot VM check against SemiBin2.

**Why.**
- E050's rule, stated before any scored run: keep if the summed NC on all
  contigs reaches 103 and no target drops by more than 2. It reached 113 (57,
  28, 28) against 97, with no target dropping and no E049 genome lost.
  Purity held (93.6–99.4%).
- Leave-one-out attribution: the groups recover 10 of the 16 long-contig
  genomes (plus a twin), and the size tie-break recovers 5 of the 6 tie-break
  genomes. Every recovered genome needs exactly one of the two changes.
- Fragment-required NC is 65 against SemiBin2's 53, so M2's fragment gate is
  met on the MAM targets.
- *Why the node-size grids were dropped:* added to the groups, they gave 113
  or 114 against 113, at the cost of a second 96-run grid (6–8 minutes per
  large target). Unit sizes also lost 4–5 of E049's Skin genomes, because
  selection fell for their extra candidates.
- *Why splitting was dropped:* its parts were only 25–81% pure on Skin, so
  it recovered none of its 13 contaminated genomes, and it cost 1.1 points
  of Skin purity.
- *Why E051 must change v0 before the VM check:* on a multi-split
  concatenation, one genome's contigs from several samples carry several
  copies of each marker. DAS Tool would read those copies as contamination,
  and the groups' cannot-links would block them.

**Alternatives.**
- *Groups from all long-contig pairs* (one more genome): they also join
  contigs the graph does not call neighbours, made one more chimeric bin on
  GI, and need O(m²) distances.
- *Keeping splitting for its one twin:* the pre-stated rule drops a change
  that recovers nothing in its own class.
- *A learned representation for short contigs next:* the remaining pool
  losses (31 short-contig, 27 twins, 13 contaminated) point there. But M2's
  milestone needs the multi-split check first, and the check may change what
  matters.

**Revisit** after E051's multi-split check. If v0 loses a large amount to
SemiBin2 there, the MAM-target promotions (D028, D029) are reconsidered.

## D028 — 2026-12-03: v0 becomes the default binner; E050 grows the candidate pool

**Decision.**
- **`configs/default.yaml` is v0** (E049): marker genes from SemiBin2's
  107-family panel (a declared reference, checked by SHA-256), z-scored TNF
  and 4×-weighted log depth, an exact kNN graph with 96 Leiden runs, intact
  contigs ≥ 200 kb, and DAS Tool selection. `configs/v0.yaml` stays as the
  record of E049's runs.
- **E050 adds candidates.** In order of evidence:
  1. long-contig groups that RBER's length node sizes cannot form;
  2. marker-guided splitting of contaminated candidates;
  3. breaking exact DAS Tool score ties by size.
  This revises the "marker-guided splitting first" in E049's rule.

**Why.**
- E049's rule, stated before any run: keep if v0 beats the floor on every MAM
  target and the three reach 52 NC. v0 reached 55, 21 and 21 (97) against the
  floor's 12, 1 and 0, and SemiBin2's 87.
- Selection took 97 of the pool's 105-genome ceiling (S ≥ 0.9 C), so the pool
  is the limit.
- Of the 87 reachable genomes the pool misses:
  - 16 are long-contig genomes. In 6 of them, mutual nearest neighbours are
    never joined, because of RBER's bp-squared penalty; SemiBin2 recovers all
    6. Splitting cannot help these.
  - 13 are non-twin contaminated genomes, which splitting can help. On
    multi-split data splitting matters more (E047), so it stays in E050.
  - 6 genomes were lost to the N50 tie-break, at almost no cost to fix.

**Alternatives.**
- *Splitting first, as the rule said:* it addresses fewer MAM genomes, and
  the long-contig cause is proven.
- *A learned representation now:* the short-contig losses (31) and
  composition twins (27) are larger, but no simple generator fixes them; they
  come after E050.
- *Not promoting until the multi-split dev sites are run:* the floor is the
  only prior config, and v0 beats it on every target.

**Revisit** after the binner's first VM check on the multi-split dev sites
(Oral, GI, Skin). If it loses a large amount to the floor there, or falls far
below tier 1, check the promotion again.

## D027 — 2026-12-02: Milestone 1 closes without COMEBin; its published number stands

**Decision.**
- **COMEBin is deferred.** The harness validation stands on SemiBin2 and
  VAMB within 15% of TaxVAMB 2026's numbers, with MetaBAT2 the lowest (E046).
- **COMEBin's 206** on multi-split Oral at ≥ 2 kb is used as a published
  reference, labelled as such.
- **Milestone 1 is done.** M2 starts on the Mac.

**Why.**
- In E048 the GPU set-up worked, but the Spot T4 was preempted 30 seconds
  into COMEBin. No on-demand T4 was free in us-central1-a for 3 hours (18
  tries). On 2026-11-29, none was free for 3 hours either.
- Two tools reproducing their published numbers in TaxVAMB's own protocol
  already show the harness is right; a third adds confidence, not a
  decision.
- Waiting for a T4 holds up M2, which is where the remaining time and credits
  should go (D026).

**Alternatives.**
- *Move the VM to a zone with T4s* (a second VM from a disk snapshot, plus
  SSH and runner changes): about an hour of work for one validation number.
- *COMEBin on CPU:* an estimated 15–30 VM-hours (E046).
- *Keep retrying in us-central1-a:* it costs nothing per try, but it keeps the
  milestone open with no end date.

**Revisit** if a claim needs our own COMEBin number, for example if our
binner lands within 15% of 206 on multi-split Oral. Then try a T4 in another
zone or region.

## D026 — 2026-12-02: Close milestone 1 lean; Spot VMs; credits go to our binner

**Decision.**
- **Milestone 1's last baseline** is COMEBin on multi-split Oral at ≥ 2 kb
  (E048), the last tool in the harness validation rule. COMEBin on the MAM
  targets and TaxVAMB are not run (D025 planned both where cheap).
- **Tier 1 on the test sites moves to M2's first milestone,** in one job with
  our binner.
- **Spot VMs** (`scripts/gcp.sh run --spot`) for every job that can simply run
  again.
- **External tools from now on** only when a claim needs them. M2 iterates on
  the MAM targets on the Mac; the VM is for multi-split checks and milestones.

**Why.**
- The owner asked (2026-12-02) whether the credits will last for developing
  our binner. The binner repo's VM jobs used about $39 so far, mostly baselines.
- No current decision depends on COMEBin's MAM-target numbers (M2's gate is
  SemiBin2) or on TaxVAMB's (its taxonomy step needs 100 GB+ databases).
- The test-site baselines cost the same later, and running them with our
  binner opens the sealed sets once.
- Spot prices measured for us-central1 are about 40% lower (n2-standard-32
  $0.93/hour instead of $1.55; n1-standard-16 with a T4 $0.62 instead of
  $1.11).
- No deposited bins for the CAMI II human sites were found to score instead
  (E048).

**Alternatives.**
- *Finish the full tier 2 plan now:* about $5–10 more for numbers no current
  decision needs.
- *Run the test-site baselines now:* fixes numbers early, but spends credits
  before we know what M2 needs.
- *Spot for nothing:* simpler, but every job costs about 40% more.

**Revisit** if a claim needs COMEBin or TaxVAMB on another dataset, or if
Spot VMs are preempted often.

## D025 — 2026-11-30: Mirror the reads; keep short contigs; tier 2 plans for COMEBin and CompleteBin

**Decision.**
- **Read mirror.** Every MD5-checked read file is kept in the bucket
  (`binner/reads/<site>/`, about 155 GB for the dev sites, about $3/month).
  Oral's BAMs stay until COMEBin has run; other BAMs are made from the mirror
  when a tool needs them.
- **Short contigs stay in.** The headline universe stays all contigs, and our
  binner keeps a low minimum contig length (500 bp in dl_binner) during
  research. The length cut-off is tuned once, near the end, as an ordinary
  hyperparameter on dev data. The ≥ 2 kb universe stays the secondary score.
- **COMEBin (tier 2):** on multi-split Oral with contigs ≥ 2 kb (the
  pre-filter TaxVAMB's benchmark used for every binner) and on the three MAM
  targets at its default. Not on the full GI and Skin sites unless a run there
  is cheap.
- **CompleteBin (tier 2, optional):** only at its published settings for
  headline numbers. A run with fewer epochs or other source changes to fit
  memory or time is labelled as modified and kept out of headline
  comparisons.

**Why.**
- `--aemb` keeps only mean depth. Variance across a contig, read-pair links
  and BAMs for COMEBin all need the reads again, and CAMI's server gives about
  8 MB/s (hours per site). From the bucket a site copies in minutes.
- A ≥ 2 kb score is easier, not better: on Oral 43% of assembled bp is in
  contigs under 2 kb (Skin 24%, GI 13%). A binner that drops them gives up
  genomes a stronger one can still complete. Tuning the cut-off early would
  hide the very contigs where a better representation can win.
- COMEBin on CPU or on all of multi-split Oral costs too much for one baseline;
  ≥ 2 kb is an established, published protocol, and the MAM targets are small.
- Changing a tool's training changes the tool; its numbers would not be
  its published method's.

**Alternatives.**
- *Delete reads after mapping* (the step 5 rule): saves about $3/month but
  makes every new input a slow CAMI download.
- *Keep BAMs instead of reads:* larger per site, and fixed to one reference.
- *Raise the minimum to 1–2 kb now:* faster and easier to score well, but it
  caps recovery where short contigs matter most (Oral).

**Revisit** before 2027-01-12, when the owner decides what the bucket keeps,
or if a tier 2 run shows COMEBin's ≥ 2 kb numbers far from its published
range.

## D024 — 2026-11-29: Harness validated without COMEBin; SemiBin2 elsewhere runs from split-contig depth

**Decision.**
- E046 passes for SemiBin2 (172 against 178), VAMB (181 against 198) and
  MetaBAT2 (lowest). Tier 1 starts on the rest of the dev suite now.
  COMEBin's check moves to tier 2 and runs when a T4 is free.
- SemiBin2 runs from strobealign `--aemb` depth on its split contigs on
  datasets without BAMs. This is its documented abundance mode, which needs at
  least 5 samples. The reads are mapped again for that.
- Before using that route elsewhere, check it on multi-split Oral against
  the BAM run.
- Our MetaBAT2 is not compared with its published numbers.

**Why.**
- Two different strong architectures reproduce within 3% and 9% on our data
  and scoring, so the harness is sound for them.
- Waiting for COMEBin would block the dev suite for an unknown time: no T4
  was free for more than 3 hours.
- SemiBin2 is the main comparator for milestone 2's gate, and the MAM dev
  loop has no SemiBin2 numbers without this route.

**Alternatives.**
- *Wait for a T4,* or run COMEBin on CPU (an estimated 15–30 hours, about
  $25–50).
- *BAMs for every dev site:* about 4.6 GB per sample, and only COMEBin needs
  them.
- *Whole-contig depth copied to both halves:* this is not SemiBin2's method,
  because it would make every must-link pair agree on depth.

**Revisit** if COMEBin lands outside 175–237, or if SemiBin2 from split-contig
depth differs from its BAM run on Oral by more than about 5%.

## D023 — 2026-11-28: Benchmark protocol, scored universes and the MAM dev loop

**Decision.**
- **Headline protocol:** multi-split on per-sample gold-standard assemblies
  of the CAMI II toy human sites (49 samples).
  - Every sample's reads are mapped to each site's concatenation with
    strobealign. Bins are split by sample and dropped below 200 kb.
  - Each sample's bins are scored against its own truth with strict
    thresholds.
  - NC counts distinct genomes; genome–sample pairs are secondary.
- **Two scored universes in every run:** all contigs (headline) and contigs
  ≥ 2,000 bp. A config is promoted only if it wins NC on all contigs and
  loses no large amount at ≥ 2 kb. Each tool keeps its own minimum contig
  length.
- **Dev loop:** MAM on the first sample of Oral, Gastrointestinal and Skin. A
  MAM win is confirmed on the multi-split dev sites before promotion.
- **Roles:** Oral, Gastrointestinal and Skin are dev; Airways and Urogenital
  are test, sealed.
- **Baselines:** SemiBin2, COMEBin, VAMB (TaxVAMB if feasible) and MetaBAT2.
  CompleteBin joins if a CPU pilot finishes within about 8 VM-hours. QuickBin
  joins only if time remains.
- **Harness validation:** against TaxVAMB's printed Oral numbers (the rule is
  in benchmarks.md).

**Why.**
- VAMB, SemiBin2, GenomeFace and TaxVAMB all use multi-split on per-sample
  gold-standard assemblies. COMEBin alone used the pooled co-assembly.
- *Universes.* The owner pointed out that a common contig floor alone hides a
  real advantage of tools that bin short contigs (CompleteBin, dl_binner's
  500 bp floor). All contigs alone hides grouping regressions and does not
  match the VAMB-family numbers. Two pre-declared universes cover both.
- *Counting.* The papers count distinct strains or genomes, and a genome
  present in several samples must be sized per sample.
- *Dev loop.* MAM runs are about a tenth of a concatenated site, fit on the
  Mac, and avoid concatenated mapping's depth dilution (the thesis: 0.627 of
  same-sample depth).
- *Mapper.* strobealign was measured at about 42 min per sample in E024; the
  plan needs about 55–95 VM-hours of preparation before the credits expire.

**Alternatives.**
- Only the ≥ 2 kb universe, or only all contigs: rejected above.
- The pooled co-assembly as headline (COMEBin's protocol): one paper uses it,
  and it does not reflect per-sample practice. It stays available through
  `dlbinner-oral-pooled`.
- Multi-split as the dev loop: ten times larger runs that need the VM.
- bwa-mem as in VAMB and TaxVAMB: slower, and the mapper is shared by all
  tools, so the comparison stays fair either way.

**Revisit**
- if the harness validation fails;
- if MAM and multi-split dev results disagree twice on which config is
  better;
- if the credits cannot cover steps 5 and 6.

**Amended 2026-11-28 (owner review).**
- *Baselines are tiered, not all run everywhere.*
  - Tier 1: SemiBin2, VAMB and MetaBAT2 on every dev site, MAM target and the
    test milestone.
  - Tier 2: COMEBin, and TaxVAMB if feasible, on multi-split Oral only.
  - Tier 3: CompleteBin and QuickBin, optional.
  - Why several at all: no single tool is strongest on every site and metric,
    validation needs a ranking, and their bins feed loss accounting and
    headroom (benchmarks.md).
- *Depth comes from strobealign `--aemb`*, with BAMs only for COMEBin.
- *Downloads overlap mapping.*
- *Revised estimate:* about 75–140 VM-hours for steps 5–6, which fits easily
  in the six weeks left. The step 4 pilot later measured mapping as about 15
  times faster than assumed, making step 5 about 6–8 hours on 32 vCPUs and
  download-bound (benchmarks.md). The earlier remark that it fits "only if step 4
  starts this week" overstated the deadline.
- *Correction, same day.* The account is a paid one (upgraded 2026-10-13)
  with credits, so the quotas allow 32 vCPUs and one GPU (cloud.md).
  - Step 5 may use one larger VM, sized from the step 4 pilot. That cuts
    wall-clock time at about the same cost.
  - A GPU is used only for learning baselines that are too slow on CPU.
  - Spending past the credits needs the owner's OK.

## D022 — 2026-11-28: Milestone 2 selects with DAS Tool-style marker scoring; effort goes to candidates

**Decision.**
- Milestone 2's selection stage is DAS Tool's trim-and-rescore selection,
  scored with SemiBin2's 107-family marker panel at DAS Tool's defaults.
- Binette-style intermediate bins and learned selection scores are not
  needed for now.
- Milestone 2's effort goes into candidate generation: intact long contigs,
  several grouping resolutions that join fragments, and marker-guided splits.

**Why.** E045 settles D021's revisit condition.
- On E032, SemiBin2 and SemiBin2 pre-reclustering bins, DAS Tool reaches 252
  NC (92 fragmented) and Binette 251. The union is 253 and the better single
  input 221.
- The marker score separates NC bins with AUC 0.985.
- The few misses are differences the markers cannot see.
- The ceiling of selection is the pool, not the score.

**Alternatives.**
- Binette's intermediate bins: no better here (two more single-capable, three
  fewer fragmented genomes), and about 10 times slower.
- CheckM2 estimates: heavier, and not needed while marker counts discriminate
  this well. Reconsider them on real assemblies.
- A learned selection score: E043's failed, and nothing now asks for one.

**Revisit** if selection over our own candidates falls clearly short of the
truth-assisted ceiling (`experiments/E045-marker-selection/ceiling.py`), or
if marker estimates degrade on real, non-gold-standard assemblies.

## D021 — 2026-11-27: Milestone 2 shape after E044

**Decision.**
- Do not port dl_binner's pipeline or its E031 learner as they are.
- Milestone 2 builds:
  - a simple representation (z-scored TNF + log depth) that a learned one must
    beat on E044's kNN diagnostic;
  - high-recall grouping;
  - marker-guided splitting;
  - intact long contigs as candidates;
  - marker-based selection over the whole candidate pool.
- First, E045 tests truth-free selection on the existing complementary bins.

**Why.** E044 resolves D020's revisit condition.
- The old pipeline's NC lead (222 against SemiBin2's 150) comes entirely from
  single-contig genomes.
- It trails SemiBin2 on fragmented genomes (60 against 73) because it
  over-splits.
- Its learner equals raw features on contigs ≥ 2.5 kb.
- SemiBin2 has the opposite failure (it merges), and the union reaches 253.

**Alternatives.**
- Port E031 → E023 → E032 and tune its grouping: this repeats dl_binner's
  15-experiment grouping loop on a representation that adds nothing.
- Wrap SemiBin2 and add only selection: possible as a baseline, but it is not
  our own method and keeps SemiBin2's purity problem.

**Revisit** if E045 shows that marker-based selection cannot harvest the
complementarity. Then a better selection signal comes before new grouping.

## D020 — 2026-11-27: No wholesale port of the old pipeline; measure first

**Decision.** Do not copy dl_binner's best pipeline (E027 features → E031
learner → E023 grouping → E032 selection, about ten experimental stages) into
this repo. First measure it and SemiBin2 on the standard metric (E044). Then
rebuild the parts that earn it, cleanly, in milestone 2.

**Why.** The pipeline's Oral lead came from single-contig genomes. On
fragmented genomes SemiBin2 was ahead. Its code spreads over many
experiment-specific subpackages. Copying it would import the clutter this repo
exists to avoid.

**Alternatives.** Port everything now and refactor later: high clutter risk,
and still unverified on the standard metric. Run the old code from `../dl_binner`
through an adapter: possible for E044 if it turns out cheap.

**Revisit** if E044 shows the old pipeline far ahead of SemiBin2 on NC genomes.

## D019 — 2026-11-27: Standard benchmark protocol and a sealed test suite

**Decision.**
- The headline metric is AMBER-style NC genome counts against truth.
- The default protocol is multi-sample binning with multi-split.
- The dev and test suites are separate, and test sets are sealed by the harness
  (`--milestone`, clean tree, ledger).

**Why.** dl_binner's R95 metric and its two over-used dev datasets hid the real
gap with SemiBin2 and left no untouched confirmation set ([lessons.md](lessons.md)).

**Alternatives.**
- Keep R95/T90: not comparable with any paper.
- Use CheckM2 only: biased between tools; it stays for real data.

**Revisit** after milestone 1 verifies the published protocols.

## D018 — 2026-11-27: pixi for environments

**Decision.** One `pixi.toml` and `pixi.lock` cover osx-64 and linux-64. Tools
with conflicting dependencies get separate pixi environments.

**Why.**
- dl_binner spent heavy effort on hand-made environment provenance (prefix
  hashes, admission receipts).
- A lockfile gives exact, cross-platform reproducibility for free.
- conda-forge provides PyTorch 2.14 for the Intel Mac.
- Bioconda supplies the bio tools.

**Alternatives.**
- conda environment files plus conda-lock: clunkier.
- uv/pip: no bioconda tools.

## D017 — 2026-11-27: Start a fresh repository; freeze dl_binner

**Decision.**
- Continue the project in this repository.
- dl_binner stays frozen beside it for history.
- On 2026-11-26/27 the two data disks were deleted (300 GB work and 512 GB
  taxonomy index). Small slow-to-rebuild inputs were archived first to
  `gs://dl-binner-archive-167650584170/keep-20261126/`.

**Why.**
- dl_binner's rules (AGENTS.md 70 KB, STATE.md 175 KB, per-experiment locks and
  admissions) limited it to about one observation every one to three days.
- Performance had not improved since E023.
- The idle disks cost about $2.75/day against credits that expire 2027-01-12.

**Alternatives.** Reset dl_binner in place: possible, but every search and
session would still wade through 43 experiments' scaffolding.

**Owner approval.** The owner proposed the fresh repository and approved
deleting both disks (2026-11-26 and 27).
