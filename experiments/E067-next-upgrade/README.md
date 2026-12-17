# E067 — Where the default loses genomes on real assemblies, and the next upgrade

Status: done (2026-12-17) · Verdict: next upgrade chosen (D047): the learned linker
Datasets: `cami2-oral-megahit` (design; truth used to diagnose only). Marine's real assembly
stays the holdout and is not diagnosed here.

## Question

E066 made the calibrated tolerant linker the default (D046) and gave the decision suite a
real-assembly tier. Before choosing the next upgrade, measure where the new default loses
genomes on a real assembly and how much each candidate mechanism could add. The candidates
on the table were a learned linker that uses abundance (named at the end of E066) and a
pretrained or self-supervised composition model (named on 2026-12-15: DNABERT-S as "the
strongest deep-learning candidate"; neither was written down then).

The owner asked for this to be researched thoroughly so that the next multi-day upgrade is
not one that gets dropped (2026-12-17).

## Method

All offline on the Mac, on logged bins (no VM, no new runs of the binner):
- `losses67.py`: every genome copy of at least 200 kb, classified by its best bin (bins split
  by sample, as the harness scores them), and *ceilings*: perfect versions of one mechanism
  on top of a binning. *Real* counts restrict to copies holding 90% of the genome's length
  (E066's gains66), so gains that only AMBER's assembled-bp sizing rewards are left out.
- `impurity67.py`: for the real genomes a binning loses, the foreign bp in their best bin
  by source (another genome, chimeric, ambiguous, unaligned; E066's labels) and contig length.
- `merged67.py`: which genome is merged in (taxonomy from CAMI's metadata), whether the bin
  is pooled, and how the two genomes' true abundances differ across the samples.
- `sep67.py`: an oracle of what v0's features hold, a logistic regression fitted inside each
  merged bin on the true labels, scored out of fold.
- `pool67.py`: whether v0's candidate pool holds NC versions that selection skipped.
- `graph67.py`: assembly-graph propagation, with exact end overlaps inside a sample standing in
  for MEGAHIT's graph (E066: graph neighbours overlap exactly at their ends).
- `reach67.py`: genome copies reachable (E065's definition) under the product's linker.
- `rep67.py`: the deep-learning probe, kNN same-genome precision of v0's features against a
  self-supervised contrastive encoder.

## Results

### Where the default loses genomes (`losses67-cami2-oral-megahit.json`)

| | Default (A = 8) | D043 | SemiBin2 |
| --- | ---: | ---: | ---: |
| Genomes with a copy ≥ 200 kb (perfect binning of these contigs) | 405 | 405 | 405 |
| NC genomes | 73 | 60 | 41 |
| Genomes with a real copy (≥ 90% of the genome's length) | 117 | 117 | 117 |
| Real NC genomes | 66 | 59 | 41 |

Ceilings on top of the default, NC genomes (real NC in brackets):

| Perfect version of | NC (real) |
| --- | ---: |
| none (the default) | 73 (66) |
| merging the copy's pure bins | 73 (66) |
| recruiting its unbinned contigs ≥ 1 kb | 76 (68) |
| … ≥ 500 bp | 92 (75) |
| … of any length | 179 (77) |
| cleaning its best bin | 104 (80) |
| merging + recruiting ≥ 500 bp + cleaning | 191 (106) |

- **Split bins cost nothing.** Lost copies are incomplete because their contigs are
  unbinned, or impure because other genomes are in the bin.
- **Contigs under 500 bp carry most of the headline headroom and almost none of the real
  one** (+87 NC, +2 real). D045's judgement holds on real assemblies: they count because
  AMBER sizes genomes by their assembled bp.
- **The real lever is contamination and incompleteness together:** +14 real from cleaning
  alone, +9 from recruiting alone, +40 from both, because most lost bins are both mixed and
  incomplete.

### What the lost real genomes look like (`impurity67-cami2-oral-megahit.json`)

The default loses 51 of the 117 real genomes: 14 are in a complete but impure bin, 25 in an
impure and incomplete one, 9 in a pure but incomplete one, 3 are unbinned. Their best bins
hold (median) 78% of the copy at 87% purity. The foreign bp in those 51 bins:

| Source | bp |
| --- | ---: |
| Other genomes' contigs ≥ 5 kb | 38.3 Mbp |
| Other genomes' contigs < 5 kb | 30.0 Mbp |
| Chimeric contigs | 2.8 Mbp (0.8 Mbp ≥ 5 kb) |
| Unaligned | 0.8 Mbp |
| Ambiguous (shared with a strain) | 0.7 Mbp |

- **Chimeras are not the problem here.** Removing every chimeric contig recovers 2 real
  genomes. DeepMM (bioRxiv 2026) reports +9.7% NC from splitting chimeric MEGAHIT contigs
  before SemiBin2 on CAMI; on Oral's real assembly under v0 the ceiling is 2 of 51.
- **Mixed bins are the problem:** removing other genomes' contigs recovers 11 real genomes.

### Which genomes are merged (`merged67-cami2-oral-megahit.json`)

For 49 lost real genomes with foreign bp, the genome contributing most of it:
- **25 are another genus, 15 the same genus, 9 the same species.** On real assemblies the
  partners are mostly other species, not the strains that dominated the gold standard's
  mixtures (E059: 70–86% of wrong neighbours were same-species strains).
- **Only 10 of the 49 bins are pooled versions;** 39 are per-sample bins. The pooled pass is
  not the main source of mixing.
- **Depth across samples often cannot separate them.** 33 of the 49 pairs share only one
  sample, and 23 have no sample where only one of the two is present (18 are both present in
  a single sample and absent elsewhere). For those, only composition and that one sample's
  depth can tell them apart.
- **v0's markers do not see most of it.** Of 21 impure per-sample lost bins, v0's marker
  estimate gives ≥ 5% contamination for 3 and ≥ 2% for 7. Real assemblies lose marker genes
  (true copies at 90%+ score 52–72% marker completeness), so a merged genome adds markers
  without duplicating them, and selection can prefer the merged version.

### Do v0's features hold the separation? (`sep67-a8.json`)

In the 30 merged bins with at least 5 contigs of each genome, a logistic regression fitted
on true labels (out of fold) separates the two genomes with median AUC 0.976 on TNF + depth
(17 bins ≥ 0.95), 0.92 on TNF alone and 0.90 on depth alone. By contig length (scores pooled
over bins): 0.973 under 1 kb, 0.992 at 1–2.5 kb, 0.995 at 2.5–5 kb, 0.996 above.

- This matches E061's gold-standard oracle (an in-bin linear split frees about half of the
  mixtures) and has the same limit: it is supervised inside the bin. The information is in
  the features, but v0's global kNN graph does not use it.

### Does the pool hold what selection skipped? (`pool67-cami2-oral-megahit.json`)

Only 3 genomes have an NC candidate in D043's pool that selection did not pick (pool 56 NC,
selected 60 after recruitment). **Selection is not the lever on real assemblies either.**

### Assembly-graph propagation (`graph67`, scratch output)

Exact end overlaps of ≥ 31 bp within a sample give 209,219 edges, touching 13% of contigs.
Only 66–84% join contigs of one genome (by the shorter contig's length: 84% under 300 bp,
73% at 300–500, 66% at 0.5–1 kb, 70% at 1–2.5 kb, 78% above). Spreading the default's bins
along them to unbinned contigs adds 48 Mbp, of which 40% of the labelled bp are right.
**Dropped:** inside one sample, graph branch points sit on sequence shared between related
genomes, the same reason E066's own-sample rule blocked links.

### How far is the linker from the oracle? (`reach67-cami2-oral-megahit.json`)

Clean reachable genome copies (E065's definition, pieces ≥ 95% one genome):

| Linking | Copies | Genomes |
| --- | ---: | ---: |
| None | 205 | 99 |
| Exact (E066) | 209 | 100 |
| Calibrated tolerant, A = 8 (the default) | 305 | 115 |
| … A = 12 (ε 11.9%) | 302 | 112 |
| … A = 16 (ε 15.8%) | 299 | 111 |
| Oracle: every same-genome overlap (E066) | 499 | 143 |

More tolerance adds raw reach (147, 155, 164 genomes counting every piece) but loses clean
reach, and the purity of multi-contig pieces falls from 0.80 to 0.76 and 0.71. **The linker
is limited by precision, not by finding overlaps:** divergence alone cannot tell which
overlaps join one genome (E066: AUC 0.73–0.83).

The default linker gets a third of the way from no linking to the oracle (+16 of +44
genomes). A perfect linker could add up to 28 reachable genomes; at the default's conversion
of reachable to NC genomes (73 of 115), that is roughly +15–18 NC on Oral.

## Research (2026-12-17)

- **COMEBin** (Nat. Commun. 2024) is the strongest published short-read binner in two
  independent benchmarks: Yazhini et al. (Brief. Bioinform. 2025, CAMI II and real cohorts;
  most CheckM2 high-quality bins on human gut, soil and neonatal gut) and MAG-E (bioRxiv
  2026, 3,600 simulated gut pipelines: best F-score; SemiBin2 the best precision). Its edge
  is a contrastive multi-view embedding: fragments of one contig as positive views, which
  denoises composition on short contigs. COMEBin is also the slowest (days, out of memory).
- **Embedding accuracy and binning disagree** in Yazhini et al.: GenomeFace has the best
  linear-probe embedding accuracy (pretrained on 43,000 genomes) but not the best bins;
  "clustering must match the embedding". Re-clustering every embedding with COMEBin's
  clustering changed little.
- **k-mer models match genome foundation models for binning** at a fraction of the cost
  (Çelikkanat et al., NeurIPS 2024). DNABERT-S (Bioinformatics 2025) reports binning
  comparable to SemiBin2 from sequence alone; it is trained on reference genomes, so on
  CAMI II it would be reference-assisted (E059's caveat), and E002/E003/E021 found its CPU
  cost too high at full scale.
- **DeepMM** (bioRxiv 2026): a ResNet on read-alignment features finds misassembly junctions
  in contigs ≥ 5 kb; +9.7% CheckM2 NC with SemiBin2 on MEGAHIT CAMI. Our ceiling for it is
  2 real genomes on Oral (above).
- **QuickBin** (Commun. Biol. 2026, JGI): no markers; purification by leave-one-out and
  read-pair edges to recruit short contigs. COMEBin led CAMI II's GradeBins score there.
- **Graph binners** (MetaCoAG, GraphBin2, GraphMB, BinSPreader; GraphBin-Tk 2025) propagate
  labels along the assembly graph. Measured here: the graph's edges are too often between
  genomes on these assemblies (above).
- **Recommended practices** in the benchmarks (reassembly of low-coverage bins, single- vs
  multi-sample) concern pipelines around the binner, not the binner.

### The deep-learning probe: a self-supervised contrastive encoder (`rep67-cami2-oral-megahit.json`)

Samples S6, S16 and S18 of Oral's real assembly, 96,052 contigs ≥ 1 kb (88,413 labelled).
The encoder is COMEBin's idea in small: four random fragments per contig (50–100% of its
length) with TNF recomputed and depth noised as views, an MLP (512-512-128) on v0's scaled
features, NT-Xent for 40 epochs (37 minutes on the Mac's CPU; loss 1.88 → 1.36). Share of
each labelled contig's 10 nearest labelled neighbours in its sample that are its genome:

| Space | All | 1–2.5 kb | 2.5–5 kb | ≥ 5 kb |
| --- | ---: | ---: | ---: | ---: |
| v0's features (TNF + depth) | **0.899** | **0.895** | **0.922** | **0.884** |
| Learned encoder (cosine) | 0.882 | 0.875 | 0.913 | 0.877 |
| v0's features + learned | 0.899 | 0.895 | 0.922 | 0.884 |
| TNF alone | 0.572 | 0.522 | 0.639 | 0.743 |
| Depth alone | 0.753 | 0.720 | 0.813 | 0.842 |

**The encoder does not beat v0's features, and adds nothing beside them.** E059's lesson
holds on real contigs: a representation learned from the same inputs reorganises what they
hold. TNF alone is weak at these lengths; depth carries most of the signal, and v0 already
combines both well.

## Verdict and next (D047)

**The next upgrade is a learned linker** (E068): a model that scores each cross-sample
overlap from more evidence than its divergence, replacing the calibrated threshold.

Why it, ranked against the alternatives on Oral's real assembly:

| Candidate | Measured headroom | Evidence it can be reached | Verdict |
| --- | --- | --- | --- |
| **Learned linker** | +28 reachable genomes over the default (115 → 143); about +15–18 NC at today's conversion | the default linker is precision-limited (more tolerance loses clean reach); E066's oracle uses only overlaps minimap2 found | **next (E068)** |
| Cleaning mixed bins + completing them | +40 real (+118 NC) together, +14 / +9 alone | features separate merged pairs only with true labels (AUC 0.976 inside bins, as E061); markers miss most mixing | later, after E068; needs a truth-free signal |
| Self-supervised representation | none: 0.882 against 0.899 | measured here | dropped |
| Pretrained composition model (DNABERT-S, GenomeFace, CompleteBin) | unmeasured; TNF is the weak block (0.52 at 1–2.5 kb) | trained on reference genomes, so reference-assisted on CAMI II; costly on CPU (E002–E021) | deferred to a real cohort |
| Chimera splitting (DeepMM) | +2 real | measured here | dropped |
| Assembly-graph propagation | negative (40% of added bp right) | measured here | dropped |
| Better selection | 3 genomes | measured here | dropped |
| Contigs under 500 bp | +87 NC but +2 real | D045 | not a target |

**What E068 starts with (subset first, offline, truth to score only):** the cross-sample
overlaps of Oral's real assembly, each labelled by truth, and an oracle classifier over
candidate features to bound what a learned linker can reach before any truth-free training:
- divergence, overlap length, edit counts and how clustered the edits are (E066: assembly
  errors come in clusters of 4–8 substitutions within 50 bp, strain differences do not);
- edits near contig ends, and how far each contig reaches past the overlap;
- both contigs' depth across all samples (the correlation of their profiles, and their
  ratio in the samples they share), their own-sample depth, and TNF distance.
The gate: if the oracle classifier's clean reach approaches the oracle linker's (≥ 130 of
143 genomes, from 115), build truth-free labels from v0's own bins and test NC; if it stays
near 115, the linker has nothing more to learn from these features and E068 stops there.
A neural network is used only if it beats a linear model or gradient boosting on held-out
overlaps (D042's lesson).

**Cost of E067:** none on the cloud; about 2 hours of the Mac's CPU.
