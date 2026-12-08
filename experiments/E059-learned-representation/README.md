# E059 — A learned representation for v0, measured first

Status: done (2026-12-07) · Verdict: drop (D038): raw features fail between strains; no learned metric beats them on held-out species
Branch: none (no `src` change) · Datasets: `cami2-gastrointestinal`, `cami2-oral`, `cami2-skin` (multi-split, dev)

## Question

Can a learned representation of v0's inputs put contigs nearer their own
genome than v0's raw features do, where v0 loses genomes, and does that add
NC genomes?

v0's raw features are z-scored log TNF plus 4× z-scored log depth. On these
sites the depth is the working depth (D037): the card's 10 columns plus 10
per-assembly EM columns.

Why now:
- **The representation is the part of v0 never learned.** D020/D021 kept
  raw features because E044 found dl_binner's contrastive embedding no
  better than them on contigs ≥ 2.5 kb. Deep learning is a core reason for
  the project (docs/intent.md), and M3 target 3 names a learned
  representation as a candidate for short contigs and twins.
- **There is room.** On the working depth, the share of a contig's 10
  nearest neighbours (within its sample) from its own genome is 0.87 on
  Gastrointestinal, 0.63 on Skin and 0.69 on Oral (E058's diagnostics).
- **The misses are where a representation could act.** Short-contig
  genomes (193 missed pairs at D032), contaminated candidates (148) and
  twins (167).

Held to M2's rule: a learned representation enters v0 only if it beats raw
features on E044's kNN diagnostic.

## Plan

Written before any E059 run (2026-12-06). Truth is used only in this
folder's diagnostics, on dev sites; nothing here feeds `src/binner`.

### Step 1: research (done; below)

### Step 2: where do raw features' neighbours fail? (Mac)

On v0's eligible contigs (≥ 1 kb) of E058's beside runs (the working
depth), each contig's 10 nearest neighbours within its sample in v0's
feature space, and the share from its own genome, as E057/E058 measured
it. Broken down by:
- contig length band: 1–1.5, 1.5–2.5, 2.5–5, 5–10, 10–50, ≥ 50 kb;
- the class of the contig's genome copy under the beside run: recovered
  NC, in the pool but not selected, twin, contaminated, short-contig,
  mid-contig, long-contig (E051/E054's loss classes), not reachable;
- what the wrong neighbours are: the same species (another strain), the
  same genus, or more distant;
- which block carries the signal: TNF alone, depth alone;
- two transforms that need no labels: TNF shrunk towards the sample mean by
  contig length, and TNF reduced to its leading principal components. If
  they close most of the gap, deep learning is not needed for it.

From this the note names the **target strata**: the bands and classes
holding the most missed genome copies' bp where raw features do worst.

### Step 3: a cheap ceiling (Mac)

Supervised metric learning trained on half of a site's species and scored
on the other half:
- *Split:* species (from CAMI's taxonomy, E054's table) assigned to two
  halves by a hash. Twins are same-species strains, so they stay together
  in the test half. Both directions run, so every species is scored once.
- *Models:* a linear map (a learned Mahalanobis metric) and a small MLP,
  both to a 64-dimensional unit sphere, trained with a normalised-softmax
  loss over training genomes (the face-recognition style GenomeFace uses).
  Inputs: v0's z-scored log TNF and log depth, and log length. A third
  model adds 3-mer and 5-mer frequencies, to learn whether more
  composition input helps.
- *Score:* the kNN share among the test half's contigs only, for the
  learned space and for raw features on the same contigs, by band and
  class.

**Rule (pre-registered).** The ceiling beats raw features where we lose if
its best model raises the kNN share by **≥ 0.05** in the target strata on
**at least two of the three sites**, without lowering the overall share by
more than 0.01 on any site. Otherwise E059 stops there: a learned
representation of these inputs cannot help v0, and step 4 does not run.

### Step 4: a self-supervised encoder (only if step 3 passes)

Trained per site on all contigs, without labels. Views are sub-fragments
of each contig (lengths covering the target band) with depth noise scaled
to the fragment length. The loss is contrastive (NT-Xent as COMEBin), with
contigs sharing a marker family in a sample as hard negatives. The design
and a cost estimate are written here before any VM time; the Mac runs it
first on the exact inputs (the E058 gate).

**Rules (pre-registered).**
- *Gate (M2's rule):* on all contigs, the encoder's kNN share beats raw
  features by ≥ 0.05 in the target strata on at least two sites and loses
  no more than 0.01 overall on any site. Otherwise drop, without v0 runs.
- *NC (E057/E058's H3 thresholds, against the working depth's 580):* keep
  if v0 with the encoder (replacing or beside the raw features) gains
  **≥ 11 NC** over the three sites with no site losing more than 3;
  change if it gains 1–10, or ≥ 11 with one site losing more; drop
  otherwise.

## Research: how recent binners learn their representation

Sources read in full where a mirror allowed (bioRxiv and PMC refuse
automated reading; Europe PMC served the journal versions):
- **COMEBin** (Nat Commun 2024; full text): six views per contig, the
  original plus five random segments of at least 1 kb. Each view gets its
  own 4-mer frequencies (136) and per-sample coverage mean and standard
  deviation, measured from the reads on that segment. A coverage network
  feeds a combining network; NT-Xent loss (temperature 0.07 when N50 >
  10 kb, else 0.15), batch 1,024, 200 epochs. Contigs ≥ 1 kb. Trained per
  dataset, no reference.
- **SemiBin2** (Bioinformatics 2023; as COMEBin's paper describes it):
  must-links between the two halves of a long contig, cannot-links between
  random pairs of contigs; per dataset.
- **GenomeFace** (bioRxiv 2024; abstract only): a composition network
  trained with face-recognition metric learning on over 43,000
  prokaryotic genomes, plus an abundance network, weighted by the input.
  It had the best embedding accuracy on all three CAMI II sets in Yazhini
  et al. (marine 88.0%, strain-madness 46.1%, plant 65.1%), but not the
  best binning on two of them. Its training genomes could not be read
  here; a model pretrained on reference genomes is reference-assisted on
  CAMI II, whose human-site genomes are largely RefSeq strains (E054: the
  genomes' own taxids would give +245 NC).
- **CompleteBin** (bioRxiv 2025; abstract and README): bins contigs from
  850 bp with a Transformer over sequence tokens, taxonomic embeddings
  from a Transformer pretrained on reference genomes, and "dynamic"
  multi-view contrastive learning (views of varying length). The
  pretrained genomes are not listed in the README, so it is
  reference-assisted here too. The owner's thesis found it best on short
  contigs.
- **QuickBin** (Commun Biol 2026; full text): no embedding. A small
  feed-forward network, trained on synthetic metagenomes, judges only the
  ~0.1% of contig pairs that pass cheap filters. Its 28 inputs are
  distances (3-, 4- and 5-mer cosine, Jensen–Shannon), GC, depth ratios
  and both sizes; every threshold scales with the smaller size. Contigs
  below 2.5 kb are only recruited into existing bins, under stricter
  thresholds.
- **SCGBinner** (bioRxiv 2026; abstract): single-copy-gene-guided
  contrastive learning, for long-read assemblies.
- **DCVBin** (Brief Bioinform 2026): DNABERT-S embeddings plus 4-mers in a
  variational autoencoder, for single-sample binning.
- **McDevol** (Söding lab; Yazhini et al.'s preprint): BYOL-style
  self-supervised learning with Leiden clustering, best embedding accuracy
  on strain-madness (52.2%) in that preprint.
- **Probabilistic k-mer embeddings** (UncertainGen, arXiv 2025; NeurIPS
  2024's k-mer paper): a mean and a covariance per sequence, compared by a
  Mahalanobis-type distance, so short or ambiguous fragments get wide
  uncertainty. k-mer models match DNABERT-S on CAMI II-derived binning
  sets with orders of magnitude fewer parameters.
- **The benchmark** (Yazhini et al., Brief Bioinform 2025): embedding
  accuracy is measured by a linear classifier with random contig folds,
  with no raw TNF + coverage baseline, and it did not predict binning.
  No paper we found shows a representation separating same-species
  strains of near-equal abundance.

What this means for E059:
- Everyone's views are sub-fragments: the augmentation teaches the network
  that a short fragment and its parent are one thing. That targets short
  contigs, where TNF is noisy.
- Pretrained reference models are reference-assisted on CAMI II and could
  only join the taxonomy mode's reporting. E059 learns per dataset.
- A representation of TNF and depth cannot see strains that differ by a
  few SNPs; twins stay a depth problem (E057/E058). The diagnosis checks
  this before any training.

## Results

All on the Mac. Tools:
- `kmers/` is a small Rust tool counting canonical 3-, 4- and 5-mers. It
  equals `binner.features.kmer_counts` on 2,000 sampled contigs and takes 20 s
  per site, against about 4 minutes for numpy's 4-mers alone.
- `diagnose.py`, `ceiling.py`, `ceiling_nca.py`, `recruit_oracle.py` and
  `recruit_check.py` hold the measurements, `report.py` makes the tables,
  and `common.py` holds the shared loading.

Shares are E044's kNN share normalised by the reachable maximum (a contig
whose genome copy has n other contigs can have at most min(10, n) right
neighbours), averaged over contigs.

### Step 2: raw features fail between strains

Normalised kNN share, all eligible contigs, by count (and by bp):

| Space | Gastrointestinal | Skin | Oral |
| --- | ---: | ---: | ---: |
| v0 (raw, working depth) | 0.877 (0.900) | 0.636 (0.676) | 0.693 (0.794) |
| TNF alone | 0.416 | 0.342 | 0.271 |
| depth alone | 0.810 | 0.420 | 0.606 |
| v0, TNF shrunk by length (empirical Bayes) | 0.880 | 0.637 | 0.694 |
| v0, TNF on 30 principal components | 0.879 | 0.638 | 0.696 |

v0 by length band, with the share of neighbours that are **another strain
of the same species** (wrong neighbours from other species in brackets):

| Band | GI | Skin | Oral |
| --- | --- | --- | --- |
| 1–1.5 kb | 0.870; strain 0.10 (0.03) | 0.556; 0.29 (0.15) | 0.618; 0.26 (0.12) |
| 1.5–2.5 kb | 0.865; 0.12 (0.02) | 0.617; 0.27 (0.12) | 0.696; 0.23 (0.07) |
| 2.5–5 kb | 0.872; 0.12 (0.01) | 0.676; 0.24 (0.09) | 0.770; 0.19 (0.04) |
| 5–10 kb | 0.900; 0.09 (0.01) | 0.736; 0.20 (0.06) | 0.855; 0.12 (0.02) |
| 10–50 kb | 0.917; 0.07 (0.01) | 0.785; 0.18 (0.04) | 0.903; 0.09 (0.01) |
| ≥ 50 kb | 0.917; 0.11 (0.09) | 0.818; 0.22 (0.07) | 0.908; 0.15 (0.09) |

v0 by the class of the contig's genome copy under the beside run (missed
copies only; strain and other-species shares of the neighbours as above):

| Class | GI | Skin | Oral |
| --- | --- | --- | --- |
| twin | 0.673; 0.33 (0.00) | 0.548; 0.38 (0.08) | 0.616; 0.35 (0.03) |
| contaminated | 0.903; 0.02 (0.08) | 0.713; 0.09 (0.20) | 0.799; 0.12 (0.08) |
| short-contig | 0.443; 0.55 (0.00) | 0.537; 0.36 (0.10) | 0.681; 0.24 (0.08) |
| mid-contig | 0.466; 0.53 (0.01) | 0.546; 0.44 (0.01) | 0.756; 0.20 (0.04) |
| long-contig | 0.740; 0.27 (0.01) | 0.499; 0.49 (0.04) | 0.474; 0.62 (0.02) |
| in pool, not selected | 0.982 | 0.951 | 0.953 |
| these lost classes pooled (target) | 0.674 | 0.588 | 0.686 |

What this says:
- **The errors are strains.** Of all wrong neighbours, 86% (GI), 70% (Skin)
  and 73% (Oral) are another genome of the same species. In the
  short-, mid- and long-contig classes, which E051 read as "short contigs
  need a better representation", the errors are strains too (GI 0.55 of
  the neighbours of short-contig copies). Only the contaminated class on
  Skin has more other-species neighbours (0.20) than strain ones.
- **Depth carries the signal; TNF cannot separate strains.** TNF alone
  finds 0.27–0.42 of the right neighbours, depth alone 0.42–0.81.
- **Short contigs hold little of what is missed.** Contigs under 2.5 kb
  hold 12 of the 345 missed Mb on GI, 106 of 774 on Skin and 31 of 496 on
  Oral. Most short contigs belong to genome copies that are not reachable
  at v0's 1 kb floor at all.
- **Label-free TNF denoising does nothing.** Shrinkage and principal
  components move the overall share by +0.001 to +0.003 and lower the
  target classes (−0.003 to −0.028).

**Target strata (named before step 3):** the pooled lost classes (twin,
contaminated, short-, mid- and long-contig: 0.674, 0.588, 0.686), and
contigs under 2.5 kb.

### Step 3: no learned metric beats raw features on held-out species

Two designs, both trained on one half of a site's species and scored on
the other half (two folds; `ceiling.py`, `ceiling_nca.py`).

- **From scratch, as planned** (normalised softmax, one centre per training
  genome; 30 epochs). On GI every model is below raw features, and more
  capacity is worse. The MLPs memorise their 126 training genomes (training
  loss 0.09) and confuse more strains (strain share 0.108 raw, 0.117 linear,
  0.125 MLP, 0.133 MLP with 5-mers).
- **Started at raw features** (added after the first design, because it
  cannot tell "nothing to learn" from "overfitting 126 classes"):
  - the embedding is v0's raw feature vector times learned per-feature
    weights that depend on contig length (`nca-scale`), plus a correction
    network whose last layer starts at zero (`nca-resid`, and with 3- and
    5-mers, `nca-resid-rich`);
  - the loss is NCA, a soft kNN on batches from one sample, so other strains
    compete as in the graph;
  - epoch 0 is raw features; a fifth of the training species validate, and
    the best epoch on the test fold is also reported (optimistic).

Normalised kNN share on held-out species: all contigs, the lost classes
pooled (count-weighted mean of the class means) and the two short bands.
For the models started at raw features, the honest number (epoch chosen
by validation) is raw features' own; the best test epoch is shown:

| Site | Model | all | lost classes | 1–1.5 kb | 1.5–2.5 kb |
| --- | --- | ---: | ---: | ---: | ---: |
| GI | raw features | 0.883 | 0.680 | 0.881 | 0.871 |
| GI | linear, from scratch | 0.865 | 0.650 | 0.854 | 0.850 |
| GI | MLP, from scratch | 0.842 | 0.624 | 0.818 | 0.827 |
| GI | MLP + 3-/5-mers, from scratch | 0.819 | 0.595 | 0.791 | 0.800 |
| GI | nca-scale (best test epoch) | 0.886 | 0.686 | 0.884 | 0.874 |
| GI | nca-resid (best test epoch) | 0.883 | 0.680 | 0.879 | 0.872 |
| GI | nca-resid-rich (best test epoch) | 0.884 | 0.680 | 0.880 | 0.872 |
| Skin | raw features | 0.663 | 0.617 | 0.592 | 0.647 |
| Skin | nca-scale, nca-resid, nca-resid-rich | = raw (epoch 0) | = raw | = raw | = raw |
| Oral | raw features | 0.713 | 0.702 | 0.646 | 0.713 |
| Oral | nca-resid-rich (best test epoch) | = raw (epoch 0) | = raw | = raw | = raw |
| Oral | nca-resid-rich (validation's epoch) | 0.708 | 0.677 | 0.640 | 0.708 |

**Transductive ceiling** (`ceiling_nca.py --transductive 2500`): no species
split. The model trains on every genome's contigs ≥ 2.5 kb (a fifth of
the species validate), and only contigs under 2.5 kb are scored, with
neighbours from all contigs. A self-supervised encoder sees every genome
too, so this bounds what any representation of these inputs could do for
short contigs.
- Skin, nca-resid: raw features 0.586. Training lowers it (0.544 after one
  epoch, 0.571 after ten), so validation and the best test epoch both keep
  epoch 0. With 3- and 5-mers (nca-resid-rich): the same, 0.547–0.573
  after training.
- Gastrointestinal: raw features 0.868; after training 0.854–0.862
  (nca-resid) and 0.850–0.863 (nca-resid-rich). Epoch 0 again.

On Oral only the richest model ran, as a confirmation after the rule was
already decided. Validation chose epoch 5 on one fold, which was worse on
the held-out species (0.708 against 0.713). The best test epoch is raw
features on both folds.

**The rule:** no model raises the target strata by 0.05 on any site; the
largest gain is +0.006 (GI lost classes, nca-scale, best test epoch). Step
3 fails on all three sites, so by the pre-registered rule step 4 does not
run.

- On GI the validation species choose epoch 0 (raw features) for every
  NCA model on both folds. The best epoch on test gains at most 0.004
  overall and 0.011–0.016 in the short- and mid-contig classes.
- On Skin, training makes the held-out species *worse* at every epoch
  (nca-scale: 0.746 → 0.70 on one fold, 0.587 → 0.55 on the other).
  Validation and the test-best epoch both stay at raw features. What the
  model learns about which features matter is specific to its training
  species.

### Side checks: short contigs below the floor, and completing bins

These are not representation tests, but step 2 pointed at them: most short
contigs belong to genome copies that v0's 1 kb floor makes unreachable, and
v0 leaves much of each site unbinned (assigned fraction 0.49–0.83).

*Reachable genomes by contig floor* (a copy is reachable when contigs at or
above the floor hold > 90% of it and ≥ 200 kb; truth only):

| Floor | GI | Skin | Oral | Three sites |
| --- | ---: | ---: | ---: | ---: |
| 1,000 bp (v0) | 213 | 404 | 338 | 955 |
| 800 bp | 215 | 410 | 342 | 967 |
| 500 bp | 229 | 425 | 412 | 1,066 |
| every contig | 265 | 595 | 758 | 1,618 |

*Recruitment ceiling* (`recruit_oracle.py`). Every unbinned contig of a
genome copy joins that copy's largest bin of the beside run (perfect
recruitment), scored by the harness:

| Recruited | GI | Skin | Oral | Three sites |
| --- | ---: | ---: | ---: | ---: |
| none (beside run) | 175 | 198 | 207 | 580 |
| contigs of 500–999 bp | 179 | 215 | 218 | 612 |
| every contig under 1 kb | 181 | 221 | 227 | 629 |
| unbinned contigs ≥ 1 kb | 191 | 225 | 233 | 649 |
| unbinned contigs ≥ 500 bp | 195 | 236 | 249 | 680 |

*A truth-free recruiter* (`recruit_check.py`). Each unbinned contig ≥ 1 kb
joins its nearest bin centre in v0's feature space (per-dimension spread,
a threshold and a margin). It gains little and lowers purity:

| Threshold | GI NC | Skin NC | Oral NC | precision of recruited bp |
| --- | ---: | ---: | ---: | --- |
| 1.0 | 178 | 197 | 210 | 0.42, 0.15, 0.25 |
| 1.5 | 181 | 199 | 211 | 0.33, 0.10, 0.14 |
| 2.0 | 178 | 197 | 208 | 0.30, 0.09, 0.12 |

Completing bins is the largest headroom measured so far (+69 NC from
contigs v0 already has, +100 with contigs from 500 bp). But the unbinned
contigs near a bin are mostly other genomes, often strains, or genomes with
no bin. Reaching that ceiling needs the same strain separation first.

### Follow-up (2026-12-08, during E060): a published embedding, VAMB's

Step 3 trained our own encoders. Does a published binner's learned space
do better on the same diagnostic? VAMB 5.0.4 (`vamb bin default`, seed 1,
multi-split separator C, its default 2 kb floor, 32 latent dimensions, 300
epochs) was trained on Gastrointestinal, with the working depth (D037, 20
columns) as its abundance input, so both spaces see the same inputs. It
took 1.8 hours on the Mac (6 threads). `vamb_latent.py` scores each
contig's 10 nearest neighbours within its sample, on the 81,602 contigs
both cover (v0's eligible contigs ≥ 2 kb). The scores are normalised as in
step 2 (`vamb-latent-cami2-gastrointestinal.json`).

| Space | all | all, bp | 1.5–2.5 kb | 2.5–5 kb | 5–10 kb | 10–50 kb | ≥ 50 kb |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| v0's raw features | **0.883** | 0.903 | **0.859** | **0.871** | **0.901** | **0.917** | 0.917 |
| VAMB latent | 0.870 | 0.901 | 0.842 | 0.859 | 0.888 | 0.907 | 0.917 |
| VAMB latent, cosine | 0.871 | **0.906** | 0.843 | 0.860 | 0.888 | 0.907 | 0.918 |
| both (each block unit scale) | 0.875 | 0.904 | 0.850 | 0.864 | 0.891 | 0.910 | **0.921** |

| Space | twin | contaminated | short-contig | mid-contig | long-contig | strain share of wrong |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| v0's raw features | **0.695** | **0.917** | **0.437** | **0.469** | 0.740 | 89.4% |
| VAMB latent | 0.650 | 0.893 | 0.400 | 0.457 | **0.744** | 85.6% |
| VAMB latent, cosine | 0.654 | 0.892 | 0.399 | 0.453 | 0.741 | 85.5% |
| both | 0.665 | 0.898 | 0.410 | 0.461 | 0.741 | 86.8% |

VAMB's space is behind raw features in every band below 50 kb and in
every lost class but long-contig, where they tie. Weighted by bp, it is
level. Its lower strain share of wrong neighbours is not a gain. VAMB
makes more strain errors (about 0.114 of all neighbours, against 0.108)
and more of every other kind (about 0.019, against 0.013). Adding the latent to raw
features lands between the two. **D038 stands:** on simulated data with
clean depth, a published learned space does not beat raw TNF plus depth
on this diagnostic, as our own encoders did not. Two caveats:
- the diagnostic measures neighbourhoods, while VAMB's clustering is built
  for its own space;
- real data (noisier depth, GC bias) is where learned spaces have their
  published wins.

SemiBin2's embedding was not scored. Its abundance input is its own, so
the spaces would not see the same inputs. It would also train ten
per-sample models, and the two results above make a different outcome on
CAMI unlikely. It belongs in the real-data check instead.

## Verdict and next

**Drop (D038).** Step 3 fails its pre-registered rule on Gastrointestinal
and Skin, so the self-supervised encoder (step 4) did not run and no
cloud money was spent. On these sites, raw features' errors are strains of
one species. Composition cannot see strains, and no learned metric of
TNF, k-mers, depth and length separates them better than raw features on
species it did not train on. Even labels on every genome's long contigs do
not place short contigs better. The research agrees: no published binner
shows a representation separating same-species strains of near-equal
abundance, and the newest embedding benchmark never compares against raw
TNF + coverage.

**What changes now.**
- Nothing in `src` or the default config. M2's rule stands.
- `pixi.toml` gains an `ml` environment (CPU PyTorch 2.13, its own solve
  group) for experiment scripts. The default environment is unchanged.
- E051's "short-contig" loss class is mostly a strain problem: its copies'
  wrong neighbours are strains (0.24–0.55 of their neighbours).

**Next (recommended): E060, the truth-free depth step with ties by
alignment score** (E058's plan, required before M3's milestone anyway).
Alignment scores count mismatches, so a read from one strain should stop
tying with its twin. That attacks the error this experiment found, and it
also decides whether recruitment (the +69 ceiling) can work. The gate is
this note's `diagnose.py` on the new depth: the strain share of wrong
neighbours must fall.

**When deep learning comes back** (D038):
- *A learned recruiter.* Once strains separate better, a per-sample
  classifier trained on v0's own selected bins (truth-free pseudo-labels)
  could recruit unbinned and sub-kilobase contigs with calibrated
  rejection. That is the measured +69 to +100 NC.
- *Real data.* CAMI's simulated depth is clean, which favours raw
  features. On real data (noisier depth, GC bias), learned representations
  have their published wins (Yazhini et al.: GenomeFace and COMEBin lead
  on embedding accuracy). The planned real-data check with CheckM2 is
  where to test that again, cheaply first with this note's diagnostics.

## Errors and costs

- **Cost:** no cloud money; everything ran on the Mac (about 8 hours of
  compute, mostly kNN searches).
- **Ceiling designs revised after the first results, and why:**
  - the from-scratch ceiling could not tell "nothing to learn" from
    "overfitting 126 genomes", so models started at raw features were
    added;
  - the first validation set was too easy (about 25 genomes, share
    0.97–0.99), so the best test epoch is also reported, as an optimistic
    bound;
  - the transductive ceiling answers the objection that a self-supervised
    encoder sees every genome.

  The rule did not change: each addition could only make the ceiling
  easier to pass.
- **Bugs fixed on the way:**
  - `torch.cdist` has an undefined gradient at zero distance (NaN loss);
    replaced by explicit squared distances;
  - a 1-D length column broke `standardize`;
  - the per-epoch kNN on full folds was too slow on the Mac, so each epoch
    is scored on a fixed quarter of the query contigs and only the chosen
    epochs on all of them.
- **Research access:** bioRxiv (Cloudflare check, also in the built-in
  browser; not bypassed) and PMC (CAPTCHA) refuse automated reading.
  Europe PMC's API served COMEBin, QuickBin, DCVBin and the benchmark in
  full. GenomeFace's and CompleteBin's training genomes remain unread.
