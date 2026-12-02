# E049 — M2's v0 binner: marker genes, a candidate pool and DAS Tool selection

Status: done (2026-12-03) · Verdict: keep (v0 becomes `configs/default.yaml`, D028)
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

**Scored runs.** Commit `61b64f0`, `configs/v0.yaml` (digest `69243ae8fc1a`),
on the Mac with 8 threads.

| Target | NC | NC ≥ 2 kb | MQ | Purity | Assigned | Wall | Run |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Oral s6 | **55** | 57 | 61 | 93.6% | 86.4% | 41 s + 158 s markers | `20261202T222650Z-ef80fe` |
| GI s0 | **21** | 30 | 42 | 99.1% | 61.3% | 9.6 min | `20261202T222838Z-be1fa6` |
| Skin s1 | **21** | 33 | 46 | 96.4% | 57.0% | 13.6 min | `20261202T223814Z-2eafc8` |
| Sum | **97** | 120 | 149 | | | | |
| SemiBin2 (E047) | 52 + 21 + 14 = 87 | 53 + 21 + 16 = 90 | 57 + 24 + 50 = 131 | 77–90% | 70–93% | 63–79 min each, 32 vCPUs | E047 |
| Floor (E047) | 12 + 1 + 0 = 13 | 13 | 25 | | | | E047 |

- *Runtime notes:*
  - Oral's run reused the marker table cached during the design step; that
    stage takes 158 s uncached and finds the same 8,003 marker copies.
  - On GI and Skin, markers took 195 s and 173 s, and the 96 Leiden runs 311 s
    and 557 s. Peak memory was 2.7 GB.
  - SemiBin2 ran on a 32-vCPU VM, so its wall times are not directly comparable.
- *Provenance.* The Skin run is logged as dirty: docs and experiment scripts
  changed while it ran. `git diff 61b64f0 -- src configs pixi.toml pixi.lock`
  is empty, so the binner was exactly the committed one.
- *Purity against assigned fraction.* v0 is purer than SemiBin2 on every
  target, but bins less of each assembly. It writes only bins that DAS Tool
  scores at least 0.5, and leaves the rest unbinned.

**NC by genome class** (all contigs; single-capable / fragment-required):

| Target | v0 | SemiBin2 |
| --- | --- | --- |
| Oral s6 | 23 / 32 | 17 / 35 |
| GI s0 | 14 / 7 | 9 / 12 |
| Skin s1 | 11 / 10 | 8 / 6 |
| Sum | **48 / 49** | 34 / 53 |

- v0 recovers every single-capable genome that is reachable: 48 of 48.
- On fragment-required genomes it trails SemiBin2, 49 against 53. That misses
  M2's gate ("on fragmented genomes, at least SemiBin2's count").
- *Overlap with SemiBin2* (all contigs): both recover 74 genomes; v0 alone 23;
  SemiBin2 alone 13. v0's status for those 13:
  - 8 are "never together" in v0's pool;
  - 2 are "together but contaminated";
  - 3 are lost in selection.

**Pool ceiling and selection** (`ceiling.py`, `ceiling.json`; terms below):

| Target | Reachable | Pool candidates (distinct) | NC candidates | Union | Ceiling C | Selected S |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Oral s6 | 75 | 42,593 (5,678) | 393 | 55 | 55 | 55 |
| GI s0 | 40 | 48,994 (14,110) | 105 | 23 | 23 | 21 |
| Skin s1 | 77 | 60,613 (23,885) | 103 | 27 | 27 | 21 |
| Sum | 192 | | | 105 | **105** | **97** |
| Sum, ≥ 2 kb | 221 | | | 126 | 126 | 120 |

- *Terms.*
  - *Reachable:* NC with perfect bins of the contigs ≥ 1 kb.
  - *Union:* genomes that at least one candidate recovers as NC.
  - *Ceiling:* the most NC genomes that disjoint whole candidates can reach.
- *Selection nearly matches the ceiling.* S/C = 97/105 = 0.92 (0.95 at
  ≥ 2 kb). Selection lost 9 genomes (`selection_loss.py`):
  - 6 to DAS Tool's N50 tie-break. The winner had the same marker score as an
    NC candidate of the genome and a higher N50, because it was 8–78 kb
    smaller. Its truth completeness ended at 87–90%. This is the same pattern
    as in the toy test.
  - 3 to marker estimates that disagree with truth. For example, a 4.06 Mbp
    bin with 99% marker completeness held only 79% of its genome.
- *The pool is the limit.* It offers 105 of 192 reachable genomes.

**Where the pool loses: 87 reachable genomes with no NC candidate.** All 87
are fragment-required. Each is classed by the candidate that holds most of
it.

| Cause | Oral | GI | Skin | Sum |
| --- | ---: | ---: | ---: | ---: |
| Never together: long-contig genome (median contig ≥ 100 kb) | 1 | 11 | 4 | 16 |
| Never together: short-contig genome (median contig < 10 kb) | 1 | 0 | 30 | 31 |
| Together but contaminated: composition twin | 15 | 6 | 6 | 27 |
| Together but contaminated: other | 3 | 0 | 10 | 13 |
| Sum | 20 | 17 | 50 | 87 |

- *"Together but contaminated"* means some candidate holds more than 90% of
  the genome, but never at 95% purity. *"Never together"* means no candidate
  holds 90% of it.
- *Composition twins.* The two genomes' TNF centres are closer than a quarter
  of each genome's own spread, and their depth profiles are also close. They
  are probably CAMI's simulated strains of one species, under different OTU
  ids. On Oral, three groups of 2–5 genomes, each about 2.16 Mbp, share
  GC to within 0.002. Their candidates hold them at equal shares, with no
  pure candidate. SemiBin2 recovers only one of the 27.
- *Long-contig genomes* have 2–23 contigs ≥ 1 kb, with a median contig of
  0.14–2.3 Mbp. In 6 of
  them (Oral 42986.0; GI 27397.0, 38031.0, 44483.0; Skin 37297.0, 42457.0)
  the contigs are each other's nearest neighbours in the feature space (rank
  1–3), yet no Leiden run ever joined them. SemiBin2 recovers all 6.
  - *The cause is RBER with contig length as node size.* leidenalg gains
    2(w − γ·p·nᵢ·nⱼ) by joining two nodes, where p is the edge weight per
    pair of bp. On GI's graph, p is 6×10⁻¹² to 6×10⁻¹¹ depending on the
    bandwidth. Joining a 2.55 Mbp and a 1.02 Mbp contig therefore costs
    17–160 at resolution 1, against an edge weight of at most 1. Two 2.6 kb
    contigs cost about 10⁻⁴.
  - So even the grid's coarsest setting can never put a few long contigs
    together, while genomes of hundreds of short contigs join easily.
  - The other long-contig losses are mixtures of near-identical long-contig
    genomes (GI 1367.0, 18909.1, 3498.0 and 584.0) or contigs far apart in
    feature space.
- *Short-contig genomes* (Skin) are 400–2,000 contigs with a median of about
  2.6 kb. The best candidate holds 69–90% of each.
  - Of the rest, about 6% of the genome is in contigs under 1 kb, and
    about 4% is in its own small clusters.
  - About 9% is in other genomes' clusters, spread over every length band.
  - This is the noisy-feature regime for short contigs.

**Limitation.** The marker panel is a declared reference of Pfam and TIGRFAM
family profiles. They are built from public protein families, which may
include proteins of CAMI's source genomes. The panel works at family level and
is the one SemiBin2 uses, so it gives v0 no genome-specific information that
SemiBin2 lacks.

## Verdict and next

**Keep.** v0 beats the floor on every target (55, 21 and 21 against 12, 1 and
0). The three targets reach 97 NC, over the 52 the rule asked for and above
SemiBin2's 87. At ≥ 2 kb it reaches 120 against SemiBin2's 90.
- The branch merges, and `configs/v0.yaml` becomes `configs/default.yaml`
  (D028).
- Still open: M2's gate on fragment-required genomes (49 against SemiBin2's
  53), and a VM check on the multi-split dev sites (Oral, GI, Skin) before
  M2's milestone run on the sealed sets.

**What E050 works on.** By the stated rule, S ≥ 0.9 C (97 ≥ 94.5), so E050
adds candidates. The rule's "marker-guided splitting first" is revised here,
before E050 starts, because the loss table ranks the generators differently:
1. *Long-contig groups* (16 genomes; 6 with a proven cause). Add candidates
   that the RBER node-size penalty cannot block, for example Leiden runs with
   unit node sizes, or groups of long contigs that are mutual neighbours and
   share no markers.
2. *Marker-guided splitting* of contaminated candidates (13 genomes, plus
   twins whose depth differs enough).
3. *The tie-break.* Break exact DAS Tool score ties by size before N50
   (6 genomes). It is a selection change, but cheap, and the loss
   diagnostics keep its effect separate.

Short-contig genomes (31) and composition twins (27) are the larger losses,
but they need a better representation or strain-aware depth modelling. They
come after E050.
