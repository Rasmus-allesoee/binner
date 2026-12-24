# E075 — New evidence for look-alike contigs

Status: done (2026-12-24) · Verdict: drop (D058): no evidence passes the gate · Branch:
exp/E075-lookalike-evidence (experiment scripts only; merged for the record) ·
Datasets: cami2-oral-megahit (truth: decides the gate), prjna820119-megahit (the cohort, CheckM2
and species labels), marine real untouched (milestone)

## Why this experiment (D057)

E074 found the contamination left in the encoder's near-complete bins real but look-alike: with
truth labels, gradient boosting on our evidence (embedding, depth, GC, gene content) separates
it at AUC 0.75 and a set network at 0.79, and CheckM2 cannot judge contig removal. A better model
of the same evidence will not help; a new kind of evidence might. The owner approved up to $4 of
Spot VM time (2026-12-24).

## Question

Is there a kind of evidence, cheap enough for the default or the taxonomy mode, that tells the
default's look-alike contaminants from their host genome, or joins a near-complete genome's
missing contigs to its bin, well enough to turn near misses into NC genomes on real data?

## What the room is (diagnosis on existing bins, before the rule)

- *Oral real, truth (`near75.py`, run `20261223T025721Z-3f1f0c`):* of genomes NC in no sample,
  12 have a best bin over 90% complete at purity 0.85–0.95 ("dirty"), and 8 one at 75–90%
  complete with purity ≥ 0.95 ("incomplete"). Half of the dirty bins' extra bp is unknown
  (chimeric contigs, or contigs shared by strains, which the truth counts against purity); the
  incomplete genomes' missing bp is unbinned (55% in contigs ≥ 1 kb, 43% below), 2% in other
  bins. So +10 NC on Oral real means fixing about half of all near misses.
- *Cohort, Metabuli labels (run `20261222T225534Z-be5ab7`):* bins CheckM2 rates > 90% complete
  at 5–10% contamination carry 4.0% other-genus bp (mean; NC bins 1.7%) and 10.8% other-species
  bp (NC bins 4.7%). The excess contamination is about one third another genus and two thirds
  another species of the bin's genus.

## Research audit (2026-12-24)

- *Assembly-graph refiners.* GraphBin2 and MetaCoAG use the assembly graph after binning;
  METAMVGL adds a paired-end graph (read pairs linking contigs; MEGAHIT does not scaffold, so
  these links are evidence the assembler never used) and learns both graphs' weights in label
  propagation; BinSPreader (iScience 2022) propagates bins over the graph and reports higher
  completeness at equal purity, mostly by adding short edges (mobile elements, rRNA); UnitigBIN
  and UGMAGrefiner work on unitig graphs. GraphMB (2022) puts the graph inside a GNN, for long
  reads. None reports gains on real short-read cohorts against a deep binner. Our own E067 found
  only 66–84% of one sample's exact end overlaps join one genome on Oral real, and propagation
  along them added mostly wrong bp: the graph is weak evidence there, but it was never tested as
  a feature for contaminants.
- *Pretrained composition.* GenomeFace's composition network (1–5-mers plus purine/pyrimidine
  6–10-mers, an MLP to a 512-d embedding, trained with a genus-balanced margin loss on 2 kb
  windows of 43,096 GTDB genomes) ships only inside a 2.8 GB Linux/CUDA conda package from a NERSC
  channel; the GitHub repository is empty. E069 found DNABERT-S, another species-aware
  pretrained model, worth +0.003 kNN share over 4-mers. A taxonomy-trained composition model can
  at best tell what taxonomy tells, so true genus and species labels (Metabuli on genomes GTDB
  holds) bound it: GenomeFace is extracted only if those labels separate the contaminants.
- *Beyond binners.* Graph semi-supervised learning: Correct and Smooth (Huang et al., ICLR 2021)
  matches GNNs by propagating a simple model's residual errors and predictions over the graph, so
  a graph feature plus a gradient-boosting model is the right cheap test before any GNN. Speaker
  diarization resegments clustered speech with neighbouring segments as evidence, the same role
  graph adjacency plays here. Horizontal-gene-transfer detection flags genes by codon and
  amino-acid usage that departs from the genome's own; protein-hit identity to a reference (how
  novel each gene is) is a genome-wide fingerprint too. Population genetics separates strains by
  allele frequencies and read identity, but look-alike contaminants share their host's depth
  profile, so across-sample read identity would mostly be undefined where it is needed; not
  tested here.

## Plan and rule (written 2026-12-24, before any evidence run)

Baselines (E074, Oral real, the default's bins): out-of-fold AUC for flagged contigs (another
genome or unknown) 0.746 with gradient boosting on lib74's 15 features, 0.789 with the set
network; foreign-vs-main 0.781 and 0.787. Truth NC 75, purity 0.8447 (run
`20261223T025721Z-3f1f0c`).

**Stage 1, evidence on the Mac** (free; truth only to score):
- **E-G, the assembly graph:** each sample's MEGAHIT k141 graph rebuilt from exact 140-bp end
  overlaps of its final contigs (what `megahit_toolkit contig2fastg 141` builds; checked against
  it on one sample). Per contig in a bin: degree, and the bp-weighted share of its 1- and 2-hop
  neighbours in the bin, in other bins and unbinned.
- **E-A, amino-acid usage:** the contig's 20 amino-acid frequencies (from its gene calls) as a
  distance from the bin's bp-weighted profile.
- **E-H, protein-hit identity:** the median identity of the contig's genes to their best hit in
  CheckM2's UniRef100 database, as a deviation from the bin's median.
- **E-T, Metabuli genus and species (the reference point):** whether the contig's label agrees
  with the bin's bp majority, and its species score.
- **E-GF, GenomeFace's composition:** only if E-T reaches AUC ≥ 0.85 (taxonomy is the missing
  information); otherwise skipped for that reason.
- **E-PE, paired-end links** (a VM mapping job, about $0.5–1): only if E-G shows signal that its
  edges' coverage limits (AUC at least 0.03 over its baseline, or completion reach ≥ +5 NC).

Yardsticks:
1. *Separability:* E074's gradient boosting (`diag74b`: same folds, parameters and bins) with
   each evidence added to lib74's features, then all together; out-of-fold AUC (flagged;
   foreign-vs-main) and truth NC, MQ, Q and purity when bins drop contigs scored at or above t.
2. *Graph mechanisms, simulated:* G-clean drops a bin's contig whose binned graph neighbours lie
   only in other bins; G-complete adds an unbinned contig (any length) whose binned neighbours
   within two hops lie in one bin, iterated (GraphBin/BinSPreader style). Truth NC, MQ, Q, purity.
3. *Cohort:* the same mechanisms by `checkm2-counts` (all samples and held out) with the species
   and genus check of the bp they move; for the features, their enrichment in other-genus bp.

**Gate** (STATE.md's prompt, pre-registered): an evidence source passes if it raises the
flagged AUC to at least 0.90, or a mechanism using it reaches at least +10 NC by truth on Oral
real (85) with purity not lower than 0.8447. The threshold sweep's best t is chosen with truth,
so passing through it only licenses a build whose truth-free policy must confirm it. If E-T alone
passes, the mechanism is reference-assisted and goes to `configs/taxonomy.yaml`; E-GF is then
the light candidate for the default. If nothing passes: stop and report (drop).

**Stage 2, only for a passing source:** the smallest mechanism behind a config key (refinement
after selection, or an edge term in the kNN graph); one cohort run of the default with new seeds
on the VM, the mechanism compared on that same run (a paired arm). Keep if the five held-out
samples (D25, D3, D30, D7, D9) gain at least +3 NC, or MQ +5 or Q +1% without losing NC; total
NC and Q not lower; Oral real purity not more than 0.01 lower; run time at most 10% longer.

Budget: at most $4 of Spot VM time (C3D).

## Results (2026-12-24, all on the Mac; no VM time)

**The graph rebuild is exact.** `graph75.py` finds MEGAHIT's joins as 141-base end overlaps
(the joined contigs share a whole k-mer); on Oral real's S6 it lists the same 6,560 joins as
`megahit_toolkit contig2fastg 141` (MEGAHIT 1.2.10), and no other. The graphs are sparse: Oral
real has 69,355 joins over 1.25 million contigs (12% of contigs ≥ 1 kb have one; 27% of binned
bp), the cohort 248,193 over 1.76 million (23%; 46% of binned bp).

**Separability on Oral real (truth; `evid75.py`; E074's bins, folds and model; 126,533 contigs,
27,634 flagged, 14,908 of another known genome).** Best truth NC is at threshold 0.9 for every
arm.

| Arm | AUC flagged | AUC foreign vs main | Best truth NC (purity) | Run |
| --- | ---: | ---: | --- | --- |
| E074's features (base) | 0.746 | 0.781 | 75 (0.8485) | `20261224T013433Z-c2bbdb` |
| + assembly graph (G) | 0.769 | 0.789 | 76 (0.8486) | `20261224T013045Z-738b4a` |
| + amino-acid usage (A) | 0.745 | 0.778 | 76 (0.8484) | `20261224T013444Z-ab430e` |
| + protein-hit identity (H) | 0.749 | 0.785 | 75 (0.8485) | `20261224T013454Z-6af8ad` |
| + Metabuli genus and species (T) | 0.784 | 0.834 | 77 (0.8506) | `20261224T013033Z-3a0277` |
| + G, A and H | 0.779 | 0.800 | 76 (0.8486) | `20261224T013504Z-27c16f` |
| + all | 0.804 | 0.844 | 77 (0.8508) | `20261224T013023Z-7784f6` |

The bins as they are score 75 NC at purity 0.8447 (`20261224T012928Z-4f79d8`, as the default's run
`20261223T025721Z-3f1f0c`). The base arm reproduces E074's 0.746 exactly. Graph features exist for only 18% of the bins'
contigs; protein-hit identity for 71%.

**Graph mechanisms (`mech75.py`).**

| Mechanism | Oral real truth NC, MQ, Q, purity | Moved bp: own genome (truth) | Run | Cohort NC, MQ, Q by `checkm2-counts` (held out NC) | Cohort moved bp: own genus |
| --- | --- | --- | --- | --- | --- |
| Before | 75, 110, 89.09, 0.8447 | | `20261224T012928Z-4f79d8` | 319, 533, 417.3 (191) | |
| complete-1 (label propagation) | 73, 106, 86.56, 0.8279 | +26.0 Mbp, 38% | `20261224T012938Z-99efd1` | 301, 506, 392.8 (177) | +158 Mbp, 47% (other genus 27%) |
| complete-1d (and depth within 2×) | 73, 108, 88.55, 0.8389 | +10.9 Mbp, 45% | `20261224T012948Z-2cf11a` | 319, 520, 407.3 (187) | +66 Mbp, 58% (24%) |
| clean-1 (neighbours only in other bins) | 68, 110, 88.38, 0.8460 | −12.8 Mbp, 22% foreign | `20261224T012959Z-92c84e` | 215, 539, 404.4 (131) | −78 Mbp, 91% own genus |
| clean, then complete-1d | 70, 108, 87.50, 0.8375 | | `20261224T013011Z-ae7dd4` | 229, 513, 380.2 (137) | |

**Cohort, against genus labels (`evid75.py cohort`).** In bins `checkm2-counts` rates > 90%
complete, contigs whose Metabuli genus differs from the bin's majority are separated from the
rest at AUC 0.889 by E074's features alone; the graph adds 0.013, amino-acid usage 0.005,
protein-hit identity 0.004, all three 0.019 (0.908). Other-genus contamination is not the
look-alike part on real data; the look-alike part is the same genus.

**Selection room (`sel75.py`, Oral real).** Of 51,726 distinct pool candidates of at least 300 kb,
1,645 are NC by `checkm2-counts`; 157 lie mostly outside the final NC bins, 21 after removing
duplicates. By truth none of the 21 is an NC genome the final bins lack. A better selection over
the same pool has no room on Oral real (E070's bound was +6 over Binette-style candidates).

**Conditional arms.** E-GF (GenomeFace) was skipped: Metabuli's genus and species labels reach
only 0.784 (rule: 0.85), and GenomeFace's genus-balanced composition model cannot know more
taxonomy than the labels. (This paragraph first said "true" labels; they are Metabuli's. The
recheck below repeats the arm with CAMI's true labels.) E-PE (paired-end links, a VM mapping job) was skipped: the graph added 0.023
AUC (rule: 0.03) and its completion lost NC (rule: +5). No VM time was spent.

## Verdict (drop, D058)

The gate fails on both routes. No evidence source reaches AUC 0.90 (the best, all together with
reference labels, 0.804), and no mechanism reaches 85 true NC on Oral real (the best 77, +2, with
reference labels; the graph mechanisms lose 2–7). Nothing enters `src/binner`.

- *The assembly graph is weak evidence on real assemblies.* Joins exist for a fifth of the binned
  contigs, and where they exist they join other genomes about half the time: GraphBin-style
  completion adds DNA at 38–45% precision (truth) or 47–58% own genus (cohort), and graph
  cleaning removes mostly the bin's own DNA (91% own genus on the cohort). E067's finding for
  exact overlaps holds for MEGAHIT's own graph.
- *Coding-level composition and protein-hit identity add nothing to TNF and depth.*
- *Even reference taxonomy separates the leftover contamination poorly* (0.784 flagged, 0.834
  foreign): it is mostly chimeric contigs and other species of the same genus (first written as
  "unknown contigs, shared by strains or chimeric"; the recheck below splits it). Other-genus contaminants are already separable on the cohort (0.889).
- *Selection has no room* on Oral real by truth.

**Cost:** none on the cloud; about 1.5 hours of the Mac.

## Recheck after the verdict (2026-12-24, `recheck75.py`)

The owner asked whether any part of E075 is still worth having. Two claims above needed a check.

**True labels in place of Metabuli's.** The label arm (T) used Metabuli's GTDB labels. With CAMI's
true genus and species (E054's genome taxonomy) in their place (threshold 0.9, as above):

| Labels in arm T | AUC flagged | AUC foreign vs main | Truth NC, MQ, Q, purity | Run |
| --- | ---: | ---: | --- | --- |
| Metabuli (E075) | 0.784 | 0.834 | 77, 111, 91.1, 0.8506 | `20261224T013033Z-3a0277` |
| True wherever the truth knows the genome | 0.915 | 0.843 | 80, 122, 103.6, 0.9162 | `20261224T090203Z-b9985b` |
| True values where Metabuli gives a label | 0.842 | 0.862 | 77, 116, 96.2, 0.8728 | `20261224T090223Z-43f144` |

With every evidence (+all): true 0.930 and 0.870, 80 NC (`20261224T090213Z-f99b2e`); at
Metabuli's coverage 0.858 and 0.876, 77 NC (`20261224T090233Z-707887`). The second row leaks: a
missing label marks exactly the contigs the truth calls unknown (half the flagged set), so the
model removes them by the missing label, which no real classifier can do. The third row keeps
Metabuli's missing labels and is the fair ceiling (its unknown contigs keep Metabuli's GTDB names,
which can differ from CAMI's NCBI names, so its flagged AUC still flatters it). Against contigs of
a known other genome, perfect labels reach 0.84–0.88, under the gate's 0.90, and truth NC stays
77. GenomeFace's skip stands on true labels.

**The unknown part is mostly chimeric, not shared by strains.** E066's label status splits the
extra DNA in the default's 31 near-miss bins (> 90% complete, purity 0.85–0.95, truth; a genome
can have such a bin in one sample and an NC bin in another): chimeric contigs 51%, another known
genome 37%, ambiguous (shared by strains) 8%, unaligned 5%. Over all bins: another genome 49%,
chimeric 24%, ambiguous 24%, unaligned 3%. Dropping every chimeric contig from the bins (a truth
oracle) gives 78 NC, MQ 115, Q 96.6, purity 0.878 (`20261224T090243Z-f159e9`): +3, under the
gate's +10. Misassembly correction before binning (metaMIC, ResMiCo) is therefore not worth an
experiment on this evidence.

**The verdict stands.** Every ceiling on Oral real is below the gate's 85: perfect taxonomy 77,
all evidence trained on truth 77, a perfect chimera filter 78, a better selection 75. What E075
leaves is knowledge and tools, not a mechanism: the near misses on Oral real (12 genomes with a
dirty bin, 8 with an incomplete one, none NC in any sample) cannot be repaired by any evidence we
have tried, so further NC must come from genomes that are now far from NC.
