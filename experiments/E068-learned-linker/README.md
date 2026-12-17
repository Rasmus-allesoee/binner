# E068 — A learned linker: better link decisions for the virtual co-assembly

Status: done (2026-12-17) · Verdict: **drop** (D048): the gate failed; steps 4–5 were not run
Branch: `exp/E068-learned-linker` · Datasets: `cami2-oral-megahit` (design; truth used only
to label and score), then, only for a winner, `cami2-marine-megahit` (holdout, once)

## Question

E067 found D046's calibrated tolerant linker limited by precision on Oral's real assembly:
it makes 115 genomes reachable with clean pieces (E065's definition; pieces ≥ 95% one
genome), an oracle that trusts every same-genome overlap 143, and raising the tolerance
lowers clean reach (A = 8, 12, 16: 115, 112, 111). The linker decides each overlap by one
number, its divergence, against a threshold, and divergence alone separates one genome from
two with AUC 0.73–0.83 (E066). Can a model that scores each cross-sample overlap from more
evidence (the edit pattern, the contigs' ends, both contigs' depth across samples,
composition, and what other contigs say about the pair) make better link decisions, and do
better decisions give more NC genomes?

## Plan

All offline on the Mac first, on Oral's real assembly (local data). Truth only labels and
scores; nothing in this folder reaches `src/binner` until a truth-free version wins.

1. **Candidates** (`cands68.py`). Every cross-sample overlap the product's tolerant search
   finds at a generous tolerance (A = 16, ε 0.158: a superset of the default's overlaps,
   since a walk that stays within a smaller budget is the same walk), with the alignment's
   edits re-walked to record where they fall. Truth class per overlap: same genome, other
   genome, unknown (E066's labels).
2. **Features** per overlap, computed truth-free:
   - *alignment:* length, edits, divergence and divergence over the run's calibrated q10,
     substitutions against indels, clusters of edits (within 20 bp), the densest 50-bp
     window, edits in the overlap's first and last 50 bp against its middle, the longest
     exact run;
   - *geometry:* dovetail or containment, both contigs' lengths, how far each reaches past
     the overlap;
   - *depth:* both contigs' per-assembly EM depth in all samples (the `_asm_em` columns):
     the distance between their profiles, their own-sample depths and ratio;
   - *composition:* 4-mer distance between the two contigs, GC difference;
   - *context:* how many other candidates each end has, how many of them come from the
     other contig's sample, and how many third contigs overlap both (support).
3. **Arms**, each laid out by the product's own steps (ambiguous ends, `_accept`, layout)
   and scored by E066's `sweep.score` (raw and clean reach, piece purity):
   - the default (A = 8): reproduces 115;
   - *perfect decisions on the candidates:* a candidate is kept iff both contigs are
     labelled with one genome; with and without the ambiguity rule. This is the ceiling a
     classifier on these candidates can reach (E066's 143 came from minimap2's overlaps);
   - *oracle classifiers:* gradient boosting (sklearn's histogram GBM) and a logistic
     regression, fitted on truth labels, scored out of fold with folds grouped by genome
     (the product's model will be applied to genomes that v0 has not binned), at
     thresholds 0.3, 0.5, 0.7, 0.9; and divergence alone as the control;
   - *mutual best overlap* (each contig end keeps only its best-scoring candidate, and a
     link needs both ends to agree, as assemblers' best-overlap graphs do): with the
     classifier's score and with divergence.
4. **Truth-free model** (only if the gate passes): labels from v0's own per-sample bins,
   available inside the pooled pass (positives: overlaps between contigs of two samples'
   bins that match each other; negatives: overlaps between contigs of confident bins that
   do not), the same features and model, applied in `pass66.py`'s pooled pass on Oral's
   real assembly (Spot VM): NC, real NC, purity, run time.
5. **Holdout and regression** (only a winner): marine's real assembly once. The learned
   decisions replace the tolerant path only; where the calibrated tolerance is 0 (every
   gold-standard site, D046) the exact linker runs unchanged, so the gold-standard suite
   (742) holds by construction; a test checks that pieces are identical there.

A neural network (an MLP, or a graph network over the overlap graph) is tried only if it
beats gradient boosting on held-out overlaps (D042).

### Decision rule (written before any run)

- **Gate after step 3** (oracle classifier, truth labels, out of fold by genome; the best of
  the four thresholds): continue if its clean reach is **≥ 130 genomes** (from 115). If
  perfect decisions on the candidates themselves reach fewer than 143, continue also if
  the classifier closes **at least half the gap** from 115 to that ceiling **and adds at
  least 8 genomes**. Otherwise stop: report whether the remaining gap is in finding
  overlaps (perfect decisions low) or in deciding them (perfect decisions high, classifier
  low), and recommend the next prompt.
- **After step 4** (truth-free, Oral's real assembly, against the default's 73 NC):
  - *keep and go to step 5:* NC ≥ 78, real NC ≥ 66, won ≥ 2 × lost, purity ≥ 0.8434
    (default 0.8484 − 0.005), pass time ≤ 2 × the default's;
  - *modify (one revision, said why):* NC 74–77;
  - *drop:* NC ≤ 73.
- **After step 5:** promote to the default if marine's real assembly has NC ≥ 88 (the
  default's) with lost ≤ 2, and the real-assembly tier gains at least +5 NC in all.

**Cost.** Steps 1–3 on the Mac, no cloud cost (a few hours of CPU, run under `nice`).
Step 4: about 30 minutes of a 16-vCPU C3D Spot VM (under $0.5); step 5: about an hour
(under $1). Cap: $5 without asking the owner again.

### Related work (2026-12-17)

- **GNNome** (Vrček et al., Genome Research 2025) scores the edges of an assembler's overlap
  graph with a graph neural network trained on simulated reads from a curated reference,
  then decodes contigs greedily from the scores; DipGNNome (bioRxiv 2025) extends it to
  diploid genomes with beam search. It is the closest published model of this experiment's
  idea, a learned decision per overlap, and the natural deep-learning form of it: message
  passing over the cross-sample overlap graph instead of hand-made context features.
- **COBRA** (Chen et al., Nature Microbiology 2024) joins one assembly's contigs at their
  assembler-made end overlaps when the two contigs' coverage agrees and paired reads span the
  join: coverage and read linkage as the evidence for a join. Read pairs are not available to
  the pooled pass today (the depth step keeps only depth).
- **PlasMAAG** (bioRxiv 2025) links contigs of different samples at ≥ 98% identity over
  ≥ 500 bp as a graph signal for a VAE; **MAGmax** (Bioinformatics 2025) merges and reassembles
  bins of one genome across samples, at the level of bins rather than contigs; **Contigger**
  (PyPI, unpublished) merges overlapping contigs of several assemblies at a fixed identity.
  None learns which overlaps to trust.
- A MetaBAT developer and the MetaHipMer authors report that deduplicating or merging
  multi-assemblies tends to make chimeras across strains and species: the failure this
  linker has to avoid.

## Results

All on Oral's real assembly, offline on the Mac (no cloud cost, about 3.5 hours of CPU).
Files: `cands68-`, `fit68-`, `arms68-`, `self68-`, `wrong68-cami2-oral-megahit.json`.

### Candidates (`cands68.py`)

14,580,269 overlaps at ε 0.16 (26 minutes on 4 threads), 12,232,040 across samples:
2,005,194 join one genome, 2,247,856 two genomes, 7,978,990 touch a contig without a truth label
(mostly *ambiguous* contigs, sequence two genomes share, which are hubs of the overlap
graph). Within the default's tolerance (ε8 = 0.079) 1,823,942 labelled candidates join one
genome and 1,484,592 two: **45% of the labelled candidates the default considers are wrong.**

### What perfect decisions reach (`arms68.py`; clean = pieces ≥ 95% one genome)

| Arm | Links | Piece purity | Raw genomes | Clean genomes (copies) |
| --- | ---: | ---: | ---: | ---: |
| No linking | 0 | — | 99 | 99 (205) |
| **Default** (A = 8; the product's 115, 305) | 1,590,856 | 0.796 | 147 | **116 (306)** |
| Perfect, default's ambiguity voters | 1,129,656 | 1 | 133 | 133 (426) |
| Perfect, only the default's candidates | 1,137,585 | 1 | 132 | 132 (426) |
| Perfect, only links vote on ambiguity | 1,233,469 | 1 | 139 | 139 (472) |
| **Perfect, no ambiguity test** | 2,005,194 | 1 | 147 | **147 (513)** |
| Perfect plus ambiguous contigs as bridges | 1,274,065 | 0.962 | 135 | 129 (372) |
| … without the ambiguity test | 2,883,516 | 0.619 | 154 | 131 (340) |
| The default with every wrong link vetoed | 925,356 | 1 | 120 | 120 (340) |

- **Finding overlaps is not the limit; deciding them is.** Perfect decisions on the
  candidates reach 147 genomes, above E066's minimap2 oracle (143), and 132 already within
  the default's own candidates.
- **The ambiguity test costs genomes even when every link is right** (147 → 139 with link
  voters, → 133 with the default's same-sample voters), and it is what keeps the default's
  pieces as clean as they are: vetoing all of the default's wrong links reaches only 120.

### The oracle classifier (`fit68.py`; 4.25 M labelled rows, 5 folds grouped by genome)

| Model | AUC | AP | AUC by overlap length: 31–100 | 100–300 | 300–1000 | ≥ 1000 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Divergence (today's decision) | 0.737 | 0.664 | 0.598 | 0.660 | 0.792 | 0.794 |
| Logistic regression, all features | 0.748 | 0.700 | 0.598 | 0.653 | 0.793 | 0.825 |
| **Gradient boosting, all features** | **0.849** | 0.818 | 0.790 | 0.797 | 0.868 | 0.886 |

Feature blocks, gradient boosting on one held-out fold (cumulative AUC; alone in brackets):
alignment 0.725 (0.725), + geometry 0.747 (0.568), + context 0.786 (0.667), **+ depth across
samples 0.852** (0.754), + composition 0.853 (0.577). Depth carries the signal; composition
adds nothing; the decision is non-linear (logistic regression barely beats divergence).

### Its decisions do not give cleaner pieces (gate: ≥ 130)

| Decision | Links | Right share | Purity | Clean genomes |
| --- | ---: | ---: | ---: | ---: |
| p ≥ 0.3 / 0.5 / 0.7 / 0.9, default's ambiguity voters | 1.51 M / 1.36 M / 0.97 M / 0.32 M | 0.72 / 0.78 / 0.83 / 0.92 | 0.78 / 0.77 / 0.83 / 0.93 | 116 / 116 / 113 / 107 |
| p ≥ 0.5 / 0.7, only links vote | 1.52 M / 1.08 M | 0.78 / 0.83 | 0.71 / 0.77 | **117** / 115 |
| p ≥ 0.5 / 0.7 / 0.9, no ambiguity test | 3.42 M / 1.97 M / 0.55 M | 0.78 / 0.83 / 0.92 | 0.27 / 0.37 / 0.61 | 112 / 112 / 108 |
| Mutual best overlap per end, p ≥ 0.3 / 0.5 | 1.11 M / 0.97 M | 0.73 / 0.77 | 0.36 / 0.42 | 114 / **117** |
| Mutual best by divergence | 1.20 M | 0.67 | 0.28 | 111 |
| The default, links vetoed below p = 0.3 / 0.5 / 0.7 / 0.85 | 1.33 M / 1.13 M / 0.79 M / 0.41 M | 0.73 / 0.78 / 0.84 / 0.89 | 0.82 / 0.85 / 0.88 / 0.92 | 116 / 116 / 113 / 109 |
| Logistic p ≥ 0.5; p ≥ 0.7 without ambiguity test | 1.37 M / 1.69 M | 0.68 / 0.76 | 0.79 / 0.34 | 115 / 108 |

**The best is 117 against the gate's 130** (the default 116). Perfect decisions reach 147,
so the fallback clause does not apply: **the gate fails, and E068 stops here.**

### Why: pieces need about 99% right links

Perfect decisions plus a random share of the wrong candidates:

| Wrong candidates added | Right share of links | Clean genomes, links vote | … no ambiguity test |
| --- | ---: | ---: | ---: |
| 0 | 1 | 139 | 147 |
| 0.3% | 0.997 | — | 131 |
| 1% | 0.989 | 129 | 122 |
| 3% | 0.968 | 125 | — |
| 10% | 0.899 | 117 | — |

A piece is a connected component, so one wrong link merges two genomes' pieces. Reaching
130 takes about 99% right links at near-full recall; the classifier's 78–92% is far off,
and its errors fall where the pieces join: 83% of wrong candidates touch a hub end (five
or more other candidates reaching over it; right ones 71%).

**What the wrong links join** (`wrong68.py`, labelled candidates within the default's
tolerance): 76% two genomes of one species, 20% one genus, 4% further apart. Gradient
boosting tells same-genus pairs from right ones well (AUC 0.85 / 0.94 / 0.97 at 31–300 /
300–1000 / ≥ 1000 bp, against divergence's 0.65 / 0.88 / 0.94) but strains poorly
(0.75 / 0.80 / 0.84, divergence 0.58 / 0.70 / 0.72). Strains differ in sequence about as
much as a contig differs from its own genome's other assembly on these noisy reads, and
only depth across samples can separate them, which a 300-bp contig measures with a few
reads.

### Labels from v0's own bins would not have been enough either (`self68.py`)

236 of v0's 263 per-sample bins are confident (marker completeness ≥ 30%, contamination
≤ 5%). Overlaps between contigs of matched bins (mutual best partners across samples):
331,152, of which only **65% join one genome** in truth (bins hold strains and contaminants);
unmatched pairs 93% two genomes. Their contigs are long (median shorter contig 2.3 kb, all
candidates 0.4 kb). A model fitted on them scores **AUC 0.633** against truth, below
divergence alone (0.737). Step 4 as planned would have failed even with a passing gate.

## Verdict and next (D048)

**Drop the per-overlap learned linker.** The default linker (D046) stays. Per-overlap
evidence, even scored by a model fitted on true labels, separates one genome from two at
AUC 0.85, and clean pieces need about 99% right links. Its wrong links are mostly strains,
which only depth separates, and a short contig's depth is a few reads. Truth-free labels
from v0's bins are worse than divergence.

**What could still close the linker's gap (147 against 116), for the record, not next:**
decisions over pieces instead of overlaps. Merge pieces in order of confidence and judge
each merge by the evidence pooled over all overlaps between two pieces and by the pieces'
own depth profiles: a 20-kb piece's depth has about seventy times the reads of a 300-bp
contig's, and a hub's many weak links would not add up. That is an agglomerative linker
(akin to a scaffolder), a multi-day build for at most about +15 NC on Oral's real
assembly, and it still has to separate strains from depth.

**Next.** E067 found the default's lost genomes on real assemblies in bins mixed mostly
with **other species and genera** (40 of 49 partners), not strains. That is what species
labels separate. The owner has asked (2026-12-17) that being reference-assisted no longer
count against an upgrade, which reopens v0's taxonomy mode (D034–D035: Metabuli species
candidates with GTDB R226, +60 NC over three gold-standard sites, off by default as
reference-assisted) and the pretrained composition models E067 deferred. E069 tests them
where the real-assembly tier loses genomes (STATE.md has the prompt).

**Cost of E068:** no cloud spend; about 3.5 hours of the Mac's CPU.
