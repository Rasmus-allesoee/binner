# E075 — New evidence for look-alike contigs

Status: running (2026-12-24) · Branch: exp/E075-lookalike-evidence (if it touches `src/`) ·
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
