# E049 — M2's v0 binner: marker genes, a candidate pool and DAS Tool selection

Status: running (2026-12-02) · Verdict: pending
Branch: exp/E049-v0-pipeline · Datasets: `cami2-oral-mam-s6`, `cami2-gastrointestinal-mam-s0`, `cami2-skin-mam-s1`

## Question

1. Can a v0 binner built only from established parts reach SemiBin2 on the
   three MAM targets? The parts:
   - marker genes;
   - a candidate pool of intact long contigs plus many graph clusterings of
     z-scored TNF and log depth;
   - DAS Tool selection.

   SemiBin2 recovers 52, 21 and 14 NC genomes on all contigs; our floor
   recovers 12, 1 and 0 (E047).
2. Where does v0 lose genomes: in the candidate pool, or in selection?

**Why now.** E045 showed that DAS Tool's selection with SemiBin2's 107
markers takes nearly every NC bin a pool offers (252 of a 253-genome union).
So M2's effort belongs in candidate generation (D022). E044 found that
z-scored TNF plus log depth is as good a representation as dl_binner's learned
one on contigs ≥ 2.5 kb. E047 found that one global density threshold (HDBSCAN)
collapses on the hard targets. This experiment builds the first real pipeline
in `src/binner` on those three findings.

## Plan

Written before any run (2026-12-02).

**Pipeline** (`src/binner`, method `v0`; all of it truth-free).
1. *Contigs:* every contig of at least `min_contig_length` bp. The value is
   fixed by the design measurements below; 1,000 bp is the starting point,
   SemiBin2's default.
2. *Marker genes* (new stage, cached as a file):
   - pyrodigal genes in metagenome mode;
   - pyhmmer `hmmsearch` with the trusted cutoffs (`--cut_tc`) against
     SemiBin2's `marker.hmm`: 111 profiles in 107 families, merged by its 4
     alias pairs.
   - *Declared reference:* SemiBin2 2.6.1's `marker.hmm` (SemiBin commit
     `e92a621`), sha256 `a721073c…`. It is the file E045 used. Its licences
     are Pfam CC0 and TIGRFAM CC BY-SA 4.0. It is not committed; the binner
     checks its checksum.
   - *Filters, as in E045:*
     - a hit must cover at least 50% of its HMM;
     - one copy per gene and family;
     - genes that hit two families are dropped.
   - E045's split-gene merge rule is left out: it changed no selection there.
   - *Quality,* CheckM-style: completeness is families present / 107;
     contamination is extra copies / 107.
3. *Features:*
   - log tetranucleotide frequencies (136 canonical 4-mers, pseudocount 1),
     z-scored;
   - log(1 + depth), z-scored;
   - each block divided by the square root of its width, as in E044's
     reference representation, and the depth block then multiplied by a
     weight fixed by the design measurements below (E044 used 1).
4. *Graph:* exact Euclidean k-nearest-neighbour graph, k = 100 (COMEBin's
   `max_edges`).
5. *Clusterings* (COMEBin 1.1.0's Leiden grid, `leiden_grid.py`, adapted to
   our features):
   - Leiden with the RBER quality function, node size = contig length;
   - edges kept up to the 50th, 80th or 100th percentile of neighbour
     distance;
   - edge weight exp(−d / b), with the bandwidth b given relative to the
     median neighbour distance (COMEBin's embeddings live on a unit sphere,
     ours do not);
   - resolutions 1, 5, 10, 30, 50, 70, 90 and 110.

   Every cluster of every clustering is a candidate bin. Clusters without
   markers can never be selected.
6. *Intact long contigs:* every contig of at least 200 kb (the bin floor) is
   also a candidate on its own. dl_binner's lead on single-contig genomes came
   from keeping them whole (E044).
7. *Selection:* E045's DAS Tool 1.1 re-implementation with its defaults
   (score ≥ 0.5, duplicate penalty 0.6, megabin penalty 0.5), moved into
   `src/binner`. Selected bins of at least 200 kb are written.

**Terms, for the owner.**
- A *kNN graph* links each contig to its k most similar contigs.
- *Leiden* splits such a graph into communities: groups of contigs that are
  more connected to each other than chance predicts. The *resolution* sets
  how small the communities get. RBER is the "chance" model: a random graph
  with the same density.
- Running Leiden at many settings gives clusterings from coarse to fine.
  Different genomes are best recovered at different settings, and selection
  picks the best bin for each genome.
- COMEBin runs the same grid but keeps only the single best clustering.
  CompleteBin keeps several and dereplicates them. Per-bin selection over all
  of them is the step beyond both.

**Design measurements**, run first and reported as such (truth used, dev
targets only, in this folder):
- *Length floor:* the NC ceiling on all contigs when only contigs of at least
  1,000, 1,500, 2,000 or 2,500 bp can be binned (perfect bins). Short contigs
  count against completeness in the headline universe, so this measures what
  each floor gives up.
- *Depth weight:* E044's kNN diagnostic (k = 10, same-genome neighbour
  fraction by length band) at depth weights 0.5, 1, 2 and 3 relative to TNF.
- *Grid size and runtime:* cluster counts and seconds per Leiden run on the
  largest target (Skin s1, about 50,000 contigs ≥ 1 kb).

These fix `min_contig_length`, the depth weight and the grid in
`configs/v0.yaml` before the scored runs. Any change is written here first.

**Design results** (`design.py`, `design.json`; 2026-12-02, before any scored
run).

*1. NC ceiling on all contigs when only contigs ≥ L can be binned* (perfect
bins; fragment-required NC in brackets):

| Target | ≥ 500 | ≥ 750 | ≥ 1,000 | ≥ 1,500 | ≥ 2,500 | no floor |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Oral s6 | 75 (52) | 75 (52) | 75 (52) | 75 (52) | 74 (51) | 87 (64) |
| GI s0 | 64 (50) | 58 (44) | 40 (26) | 39 (25) | 39 (25) | 67 (53) |
| Skin s1 | 79 (68) | 78 (67) | 77 (66) | 22 (11) | 22 (11) | 90 (79) |

- A floor above 1 kb is ruinous on Skin s1: 77 reachable genomes fall to 22.
  Many Skin genomes keep about 10% of their DNA in 1.0–1.5 kb contigs.
- Contigs under 1 kb matter on GI s0: 40 reachable genomes at ≥ 1 kb, 64 at
  ≥ 500 bp. Recruiting short contigs late is therefore a large lever for a
  later experiment, not for v0.

*2. kNN same-genome fraction* (k = 10, all contigs ≥ 1 kb, all bands):

| Depth weight | 0.5 | 1 | 2 | 3 | **4** | 6 | 10 | depth only |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Oral s6 | 0.639 | 0.704 | 0.769 | 0.804 | **0.824** | 0.842 | 0.850 | 0.845 |
| GI s0 | 0.592 | 0.635 | 0.656 | 0.660 | **0.660** | 0.659 | 0.658 | 0.665 |
| Skin s1 | 0.603 | 0.683 | 0.741 | 0.757 | **0.759** | 0.753 | 0.732 | 0.648 |

- With ten samples, depth carries more of the signal than TNF. Equal
  weight (E044's reference) is not the best here.
- The best weight differs by target: about 10 on Oral, 4 on Skin, flat above
  2 on GI. Weight 4 is within 0.03 of each target's best.
- Short contigs gain most from depth: on Oral, 1.0–1.5 kb contigs rise from
  0.478 at weight 1 to 0.754 at weight 4.

*3. Runtime on Skin s1* (49,679 contigs ≥ 1 kb, depth weight 4):
- exact kNN with k = 100 takes 26 s and gives 3.97 million undirected edges;
- one Leiden run takes 8–16 s;
- resolution 1 gives 125 clusters (56 of at least 200 kb), 30 gives 781
  (144), and 110 gives 2,005 (224).

So COMEBin's resolution range spans coarse to fine with contig lengths as
node sizes.

**Settings fixed from these** (`configs/v0.yaml`):
- `min_contig_length` 1,000 (SemiBin2's default, so eligibility matches it);
- depth block weight 4;
- the full grid: edge percentiles 50, 80 and 100; relative bandwidths 0.25,
  0.5, 1 and 2; resolutions 1, 5, 10, 30, 50, 70, 90 and 110. That is 96
  Leiden runs, about 5 minutes on 4 workers for Skin s1.
- COMEBin's seed fixing is on: the contigs carrying the median marker
  family keep separate communities.

**Scored runs.** `binbench run --config configs/v0.yaml --label
E049-v0` on each target. Reported:
- NC on all contigs (headline) and at ≥ 2 kb;
- MQ, bp-weighted purity, assigned fraction and runtime;
- NC split by genome class: single-capable (the longest contig holds more
  than 90% of the genome, E044) or fragment-required.

**Pool ceiling** (experiment folder only, truth used after selection):
- E045's `ceiling.py` on v0's own candidate pool, rebuilt from the pipeline's
  `candidates.npz` (every Leiden labelling) and the long contigs. It gives the most NC genomes that disjoint whole candidate
  bins can reach, with truth, split by genome class.
- Compared with what selection recovers, and with each target's perfect-bin
  ceiling (87, 67 and 90).

**Decision rule** (stated before any run):
- **Keep** (merge the branch, and `configs/v0.yaml` becomes
  `configs/default.yaml`): NC on all contigs beats the floor on every target
  (more than 12, 1 and 0), and the three targets together reach at least 52
  of SemiBin2's 87 (60%).
- **Modify** otherwise. There is no drop: v0 is the base every later stage
  builds on, and the ceilings below say which stage to fix.
- **What E050 works on.** S is v0's selected NC and C the pool's whole-bin
  ceiling, both summed over the three targets.
  - S ≥ 0.9 C: selection is not the limit, so E050 adds candidates
    (marker-guided splitting first, E047).
  - S < 0.8 C: E050 fixes selection, guided by a loss diagnostic like E045's.
  - In between: whichever loses more genomes.

**Cost.** Mac only, no cloud. Each target should take minutes to tens of
minutes.

## Results

Pending.

## Verdict and next

Pending.
