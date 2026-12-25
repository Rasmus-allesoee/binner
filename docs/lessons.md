# Lessons from dl_binner

What 43 experiments (E001–E043, September 17 to November 26, 2026) taught us.
Evidence lives in the frozen repo at `../dl_binner`. Paths below are relative to
it, and its branch `competitive-genome-assignment` holds the last state. The
private archive bucket keeps the bulky evidence ([cloud.md](cloud.md)). Add to
this file when a new experiment teaches something durable.

## The short version

1. **We measured ourselves with a home-made metric on two over-used dev
   datasets, so we never saw where we stood against the field.** Under that
   metric we "beat" SemiBin2 on Oral. On genomes that need several contigs,
   which is what standard benchmarks count, SemiBin2 was clearly ahead.
2. **Plain marker selection works; the candidate pool is the limit.** E043's
   learned scorer could not pick the best bins from its bank. In E045, DAS
   Tool's selection with SemiBin2's 107 markers recovered 252 of the 253 NC
   genomes in the union of dl_binner's and SemiBin2's bins.
3. **The representation was never measured directly** in dl_binner; about 15
   experiments tuned downstream grouping instead. E044 measured it. On contigs
   ≥ 2.5 kb the learned embedding is no better than z-scored TNF + log depth.
4. **Process cost dominated.** By the end, roughly one scientific observation
   took one to three days of launch, lock and admission engineering.
5. **Several ideas genuinely helped.** Among them: marker-based selection, a
   bootstrap-preserving contrastive learner, density-adaptive grouping, and
   keeping intact long contigs whole. They are worth rebuilding cleanly, not
   copying.

## The standard-metric reading (E044, 2026-11-27)

Scored on the pooled Oral GSA (`dlbinner-oral-pooled`), 200 kb bins, NC against
assembly-conditional truth.
[Note and run ids](../experiments/E044-oral-standard-metric/README.md).

- **The old lead was single-contig genomes only.** 162 of 797 genomes can be NC
  from one contig.
  - E040 recovers all of them; SemiBin2 recovers 77.
  - On the other 635, the fragment-required genomes, SemiBin2 leads 73
    against 60. On contigs ≥ 2.5 kb it leads 107 against 77.
- **Split NC by genome, not by bin.** A genome is fragment-required when its
  longest contig is ≤ 90% of its size. Counting "multi-contig" by the
  recovering bin overstates fragmented recoveries.
- **dl_binner under-groups.** It loses fragmented genomes by splitting them
  into several pure bins and by leaving eligible DNA unassigned (about 400 Mb),
  not by contamination. In its own embedding those genomes' long contigs are
  usually each other's neighbours, so the loss is in grouping.
- **SemiBin2 over-merges.** 45% of its bp is in bins under 90% purity. Every
  single-contig genome it misses was merged into an impure bin. Its
  marker-guided reclustering supplies much of its fragmented recovery (46 → 73).
- **The two are complementary:** their NC union is 253, against 222 for the
  better one alone.
- **Neighbour purity needs a ceiling.** For genomes with few long contigs, raw
  kNN purity is capped by k, so normalise it by the reachable maximum. A
  pre-stated rule missed this and had to be revised post hoc in E044.
- **A 200 kb bin floor does not change NC counts here.** It only drops small
  bins.

## Marker selection (E045, 2026-11-28)

The pool was E032, SemiBin2 and SemiBin2 pre-reclustering bins on
`dlbinner-oral-pooled`, under the card protocol.
[Note and run ids](../experiments/E045-marker-selection/README.md).

- **Standard marker selection harvests complementary bins.**
  - DAS Tool's trim-and-rescore selection (defaults) reaches 252 NC, with 92
    fragmented genomes. Binette's reaches 251.
  - The union of the inputs is 253 (91 fragmented); the better single input is
    221.
  - No learning, no CheckM2, just counts of SemiBin2's 107 markers.
- **Marker scores rank bins well.** On 1,436 input bins of at least 200 kb,
  the AUC for truth-NC is 0.985.
  - The marker NC call has precision 0.94 and recall 0.87.
  - Contamination estimates agree less well with truth than completeness
    estimates (Spearman 0.58 against 0.91).
- **What markers cannot see sets the residual.** Most misses are a worse bin of
  the same genome taken over the NC one, because of:
  - equal marker scores (the N50 tie-break decides);
  - missing marker-free contigs;
  - marker-free contamination.
- **Count copies per gene, not per HMM hit.** Ribosomal L6 has two Pfam domains
  per protein. Counting hits would make 534 genes look like duplicates.
- **A 50% HMM-coverage filter already handles genes split across contigs.** An
  explicit merge rule changed no selection.
- **Selection trades assigned DNA for purity.** Assigned DNA falls from 53.8% to
  about 48%, while purity rises from 93% to 97%.
- **Diagnostic bug to avoid.** Binette merges identical bins. Scoring through its
  table made pre-reclustering bins look unscored (AUC 0.29). Score every input
  bin from one table.

## Tier 1 baselines (E046–E047, 2026-11-30)

- **SemiBin2's multi-split strength is its marker-guided reclustering.** Before
  it, SemiBin2 recovers 110 NC on Oral, 93 on Gastrointestinal and 62 on Skin;
  after it, 156, 153 and 142, with purity rising from 54–65% to 81–90%. On the
  single-assembly MAM targets it adds only 2–17 genomes. M2's marker-guided
  splitting is the stage to get right on multi-split data.
- **Every tool is far below the ceiling.** The best tool recovers 22–58% of
  each multi-split site's NC ceiling and 16–60% of each MAM target's (all
  contigs). The hard MAM targets (Gastrointestinal s0: 21 of 67; Skin s1: 14
  of 90) have the most room.
- **Density clustering on raw features collapses on hard targets.** sklearn
  HDBSCAN on our 146 features makes one cluster (purity 4%) on Skin s1 and 11
  (purity 21%) on Gastrointestinal s0. Grouping needs more than one global
  density threshold.
- **Split-contig depth reproduces SemiBin2's BAM route within 5%, slightly
  low.** On Oral every number was 3–8% below the BAM run (one run each). Where
  a comparison with SemiBin2 is close, use the BAM route.

## v0 on the MAM targets (E049, 2026-12-03)

- **Established parts already beat SemiBin2 on single assemblies.** z-scored
  TNF plus weighted log depth, a COMEBin-style grid of 96 Leiden runs, intact
  long contigs and DAS Tool selection recover 97 NC on all contigs (55, 21,
  21) against SemiBin2's 87. All 48 reachable single-capable genomes are
  recovered. On fragment-required genomes v0 still trails, 49 against 53.
- **With ten samples, depth outweighs TNF.** kNN neighbour purity is best with
  the depth block weighted about 4× (equal weight is 0.03–0.12 worse). Short
  contigs gain most.
- **Selection is not the limit on our own pool either.** DAS Tool takes 97 of
  the pool's 105-genome whole-bin ceiling (E045 found the same on other
  pools). The pool offers only 105 of 192 reachable genomes.
- **RBER with contig length as node size cannot join a few long contigs.**
  The penalty for joining two nodes grows with the product of their bp, so
  two Mbp-scale contigs cost 17–160 against an edge weight of at most 1, even
  at resolution 1. Genomes of 2–5 long contigs therefore stay split. In 6 of
  them the contigs were each other's nearest neighbours, and SemiBin2
  recovered all 6.
- **DAS Tool's N50 tie-break drops marker-free contigs.** When a sub-bin ties a
  bin on marker score, its higher N50 wins, so short marker-free contigs are
  shed. That cost 6 of 9 selection losses (completeness 87–90%).
- **Composition twins are a strain wall.** 27 reachable genomes are mixed with
  a near-identical genome: TNF centres a few % of the genome's spread apart,
  similar depth. CAMI gives such strains different OTU ids, so ids do not flag
  them. SemiBin2 recovers only one of them.
- **Short contigs of fragmented genomes are the largest open loss.** On Skin,
  30 genomes of 400–2,000 contigs (median about 2.6 kb) are never more than
  90% together. Their missing parts sit in other genomes' clusters, in their
  own small clusters and below 1 kb.

## Growing v0's pool (E050, 2026-12-03)

- **Join long contigs without the bp penalty, along the graph.** Single
  linkage over the kNN graph's edges between contigs ≥ 100 kb, with shared
  marker families as cannot-links, made 10 of 16 long-contig genomes NC.
  It cost no runtime and lost no genome. Restricting merges to graph
  neighbours gave up one genome against all pairs, but made fewer chimeric
  bins.
- **More candidates can make selection worse.** A second 96-run Leiden
  grid (unit node sizes) added 28,000 distinct candidates on Skin. The union
  grew, but DAS Tool then lost 4–5 genomes it had recovered before, and
  purity fell. Add candidates aimed at a measured loss, not breadth.
- **DAS Tool's N50 tie-break is a real loss; size first fixes most of it.**
  Ranking exact score ties by size recovered 5 of 6 such genomes. In one
  case a larger, contaminated bin with the same score then won instead.
- **Seeded k-means cannot split short-contig mixtures in TNF plus depth
  space.** SemiBin2's median-family rule picks the right candidates and k,
  but on Skin the parts were only 25–81% pure. Splitting needs a better
  representation of short contigs; on these targets it is not a substitute
  for one.
- **Measure options offline on the logged pool first.** Re-running
  selection on a run's own pool reproduces its bins exactly, so design
  variants can be scored in minutes, before any scored run.

## v0 on the multi-split dev sites (E051, 2026-12-03)

- **v0's lead holds on multi-split data.** Split-and-cluster recovers 543
  NC on all contigs over Oral, Gastrointestinal and Skin, against
  SemiBin2's 451 (611 against 491 at ≥ 2 kb). Fragment-required is 367
  against 323. Purity is 96–98% against SemiBin2's 81–90%, but v0 assigns
  less of the assembly (46–79% against 53–86%).
- **For v0, split-and-cluster and cluster-and-split tie on distinct
  genomes** (544 and 539, without seeds). The thesis's SC > CS held for
  learned embeddings; with fixed TNF and depth features the clustering
  scope matters little. CS recovers more genome-sample pairs (1,104
  against 1,084) and costs 1.6–4.8 times as long, because one graph over
  all samples limits the Leiden workers by memory.
- **The two pools complement each other.** Each architecture recovers 7–11
  genomes per site that the other misses (CS's lean toward genomes held at
  ≥ 200 kb by one sample only), and DAS Tool on their union gains 4–5 per
  site (557 against 543 offline). Unlike E050's second grid, these extra
  candidates help.
- **Concatenation depth barely costs v0.** The samples that are also MAM
  targets give 26 against 28 (GI S0), 32 against 28 (Skin S1) and 57
  against 57 (Oral S6). The coverage dilution the thesis measured does not
  show in v0's counts.
- **E050's changes generalise.** Without the long-contig groups NC falls by
  13–20 per site; the N50 tie-break costs 0–5.
- **Strict marker cannot-links block real genomes.** 70 of 100 lost
  long-contig genome-sample pairs (43 of 51 on Gastrointestinal) have long
  contigs that share a marker family. Genomes carry a few duplicated
  "single-copy" markers, so a cannot-link should tolerate a few shared
  families.
- **What the pool misses on multi-split data:** of the reachable genomes no
  candidate recovers, 119 are short-contig, 113 contaminated, 99 composition
  twins (58 on Oral) and 39 long-contig. Selection takes 95% of the
  ceiling, and every genome only SemiBin2 recovers (52) is
  fragment-required.
- **Fixed Leiden seeds do not matter** (±2 genomes per site). They cannot
  be used with cluster-and-split, where every genome copy brings its own.
- **Measure what scales before the VM run.** On a three-sample Mac subset,
  Leiden cost the same 5–7 µs per edge and run in both modes, and a worker
  peaked at about 186 bytes per edge. That predicted the VM run's memory
  (55 GB peak of 128). Oral's CS Leiden still took 87 minutes against the
  50–60 estimated: on one 46-million-edge graph, the last high-resolution
  runs leave most of the 9 workers idle.
- **On Linux, a child's `ru_maxrss` includes its parent's memory at the
  fork.** Per-process peaks of spawned workers are meaningless there; use
  the machine's memory log.

## v0 on the sealed test sites (E052, 2026-12-04)

- **The dev lead carried over to unseen sites.** On Airways and Urogenital
  v0 recovers 250 NC on all contigs against SemiBin2's 216 (116%; dev
  120%), and 299 against 228 at ≥ 2 kb (131%; dev 124%). At ≥ 2 kb both
  tools recover the same share of the ceiling as on dev (v0 50% against
  49%, SemiBin2 38% against 39%), so designing on three dev sites did not
  overfit them.
- **The harness carried over too.** Our SemiBin2 lands at 105–107% of its
  own paper's counts, and our SemiBin2 and VAMB at 90–91% of TaxVAMB
  2026's, on sites none of our setup was tuned on.
- **On unseen sites v0's lead is long contigs and purity, not grouping.**
  NC from multi-contig bins is level (156 against 154; dev 112%), and on
  Urogenital SemiBin2 has more (75 against 70), as on Gastrointestinal.
  v0's single-contig NC is 94 against 62, and its purity 96% against
  81–92%. Grouping fragments is where M3 must gain.
- **v0 beats every published tool without taxonomy, but not TaxVAMB.**
  Ratios to SemiBin2 put v0 level with GenomeFace on both test sites and
  with TaxVAMB on Oral, Gastrointestinal and Urogenital. TaxVAMB's
  taxonomy is worth most on Airways (238 against 145 for COMEBin; v0 163)
  and Skin. Compare across papers by each paper's ratio to its own
  SemiBin2: absolute counts differ by evaluator.
- **Per-edge scaling predicts v0's cost.** Measured on dev, it predicted
  Airways' Leiden grid within 1.3 minutes (16.3 against 15) and the whole
  run within 2 (28.5 against 30). The machine used 40 GB, under the 64 GB
  allowed for.
- **Two SemiBin2 runs at once fit in 128 GB, but only just:** 97 GB at
  peak, when both computed features. They saved about 2 hours against
  running the sites one after another.
- **A reader of a job that is still uploading must wait for its done
  mark.** When a VM part uploads several files (ledger line, then run
  line), a fetch between the two sees half a record. Read only records
  whose last-written file exists, and reconcile leftovers only after the
  job ends (`fetch.py --final`).

## v0's pool upgrade (E053, 2026-12-04)

- **Cannot-links should tolerate a few duplicated markers.** Allowing a
  long-contig group up to 4 marker families on two or more of its contigs
  (counted over the whole group) brings back 56 of the 70 genome–sample
  pairs that E050's strict rule blocked. Added beside the strict groups,
  it gains 21 NC on the multi-split dev sites offline (564 against 543),
  with every site gaining. Only one blocked copy has more than 4
  duplicated families.
- **Add a looser candidate set beside the strict one; do not replace it.**
  Replacing the strict groups loses up to 7 of their selected pairs;
  adding them loses 1. Selection picks the better version when both are
  in the pool.
- **Single linkage's greed is the next long-contig limit.** Of the 42
  long-contig pairs still lost, 20 have long contigs that are not kNN
  neighbours (representation), and 21 have long contigs that are
  neighbours within the tolerance, but one of them joined another
  genome's group first. An order-free grouping could reach them.
- **Gains from different mechanisms overlap; measure them together.** CS
  candidates gained 14 genomes on the strict pool (E051), but only 3–4 on
  top of the tolerant groups: both were recovering long-contig genomes.
- **Price a candidate source by its slowest site.** CS's single graph over
  all of Oral's samples took 15.5 minutes, and its Leiden grid 87, against
  30 for the whole split-and-cluster run. Memory caps the Leiden workers
  at 9 on that graph, so the cost grows faster than the edge count.

## Taxonomy headroom (E054, 2026-12-04)

- **Perfect species labels would add a lot on CAMI II.** On the multi-split
  dev sites, D032's 564 NC would grow by:
  - +116 with labels on every contig;
  - +63 with species on contigs ≥ 2 kb;
  - +26 with only the genus.
  The robust use is dropping kNN edges between contigs of different labels
  before Leiden. Label-constrained long-contig groups add nothing.
- **Labels mostly fix contaminated candidates, not twins.**
  - Species labels split candidates that mix two species, and selection
    then finds cleaner ones.
  - Short contigs gain only if they carry a label, so a classifier needs
    label propagation (Taxometer-like) to reach them.
- **Composition twins are strains of one species, with near-identical
  depth.**
  - 160 of 167 missed twin pairs are same-species strains from different
    CAMI OTUs; 70 even share their NCBI taxid.
  - Their log-depth centres differ by about one depth spread, against 27–270
    for random pairs of different species. Cross-mapping between strains is
    the likely reason.
  - A strain-aware depth, not taxonomy, is the lever for twins.
- **CAMI II rewards reference overlap.** Labelling contigs with their
  genome's own NCBI taxid, which a RefSeq-based classifier can do, gives
  +245 NC (43%). Compare reference-assisted results only with
  reference-assisted ones, and prefer species-representative databases.
- **DNA language models offer species separation, not strains.** DNABERT-S
  and CompleteBin target species; no paper evaluates strains. Perfect
  species labels bound what species-level separation can add.
- **A VM experiment script must not be able to hang the VM to its cap.**
  - Three E054 jobs hung when spawned Leiden workers could not reopen their
    pool's semaphore. The cause is still unknown: the pipeline's spawn pools
    and a minimal check both work.
  - Fork workers fixed it.
  - Run each phase under `timeout`, stop the job at the first failed site,
    and check progress from the bucket, not by SSH.

## Real taxonomy in v0 (E055, 2026-12-05)

- **Noisy labels belong in the candidate pool, not in the graph.**
  - With perfect labels, cutting kNN edges between labels and adding one
    candidate per label and sample were worth the same on Skin (+81 and
    +79 NC).
  - With Metabuli's labels, cutting gave +25 and candidates +38. A wrong
    species cuts edges inside a genome for good (6.2% of them). A wrong
    candidate is only one more option, and marker-scored selection drops it.
  - Splitting candidates by label was worst: it forces every label onto
    every candidate.
- **Label the short contigs.** Species candidates built from every eligible
  contig gave +38; from contigs ≥ 2 kb only +9 (oracle: +79 and +21). The
  1–2 kb contigs complete the candidates. Metabuli's own labels on them
  (97% consistent) beat kNN-majority propagation from longer contigs (+20).
- **A real classifier recovers about half the oracle's species gain.**
  Metabuli 1.2.0 with GTDB R226 species representatives labels 95.6% of
  Skin's bp at species, 97.9% consistently. Its errors split genomes: 37 of
  the 108 split genome copies are *Neisseria meningitidis* strains spread over
  four *Neisseria* species, and most others follow GTDB's finer species
  (*H. influenzae* and *H. influenzae_I*). Measure label consistency
  (majority-mapped), not name agreement (80%), which GTDB's renaming
  undercounts.
- **How taxonomy is used decides its value.** dl_binner's E035–E040 used it
  as an extra signal and gained under 1 pp R95 on Oral. As candidates for
  marker-scored selection it adds 20% NC on Skin. (Different site, protocol
  and metric, so this is a contrast, not a measurement.)
- **Species candidates do not fix twins.** A candidate of one species merges
  its strains, so it is contaminated and selection drops it (0 of 42 twin
  pairs gained).
- **Skin's overlap with GTDB is high** (median species score 0.94). Any
  taxonomy result on CAMI II overstates what real samples with novel
  genomes get.
- **Engineering.**
  - Metabuli holds 16 + 32 × `--match-per-kmer` bytes of RAM per query
    k-mer (144 at the default of 4). On Skin its match buffer overflowed, so
    it raised the setting to 8 by itself and halved its chunks: with
    `--max-ram 110` it read the 378 GB database five times for 2.02 Gbp of
    contigs (1 h 16 min on 32 vCPUs).
  - A whole-archive unpack on a Spot VM is exposed to preemption: make it
    fast (`rapidgzip`, 10 minutes for 298 GiB) rather than resumable.
  - A job that reuses another experiment's scripts must fetch every input
    those scripts read (E055's analysis failed once on E054's all-sites
    taxonomy table).

## The taxonomy mode on every dev site (E056, 2026-12-05)

- **A choice made on one inspected site carried over.** On Gastrointestinal
  and Oral, whose labels nobody had looked at, the unchanged mode gained +13
  and +9 NC: 62% and 56% of the oracle's gain, against Skin's 48%. Over the
  three dev sites, it gives 624 NC against the reference-free 564.
- **Label consistency belongs to the classifier; splits belong to the
  site.** Metabuli's species labels are 97.2–97.9% consistent on all three
  sites. What differs is how many genome copies they split: 6% on
  Gastrointestinal, 12% on Skin, 21% on Oral. The splits come from
  species with many strains (*N. meningitidis*: 84 copies on Oral;
  *S. suis*, *C. jejuni*, *H. influenzae*). Oral's many strains also hold
  its oracle gain down.
- **Metabuli's runtime is set by its passes over the database.** Each pass
  reads the 378 GB database (9–10.5 minutes on pd-ssd), and RAM sets how
  many query k-mers fit in one pass: 724 million at `--max-ram 218`
  (n2-highmem-32), 358 million at 110. Both sites (4.2 Gbp) took 89
  minutes; the whole job 2.6 hours and about $3.80, one database fetch
  for two sites.
- **The rest of the oracle's gain is not in recombinations.** Crossing
  species labels with the graph's clusters added up to 345,000 candidates
  per site and moved NC by −1 to +1: selection already finds the good
  crossings. Genus candidates were the one extra to gain on every site, and
  only +12 NC over the three. The remaining gap comes from label errors on
  strain-rich species and from twins (106 of Oral's 259 misses), which
  species candidates merge.

## Strain-aware depth (E057, 2026-12-06)

- **Correct depth is a real lever for twins.** The truth-calibrated oracle
  depth gains 41 NC over the three dev sites (564 → 605) and 71 of the 167
  missed twin pairs. It also raises every site's kNN same-genome share
  (0.85 → 0.93, 0.61 → 0.69, 0.65 → 0.80), so better depth helps all
  genomes, not only twins.
- **EM needs distinct targets.** On a multi-split concatenation, 49–91% of
  a sample's mapped bases are tied between copies of one sequence in
  different assemblies. EM gives such reads to whichever copy explains
  them over the least length. Each contig's depth then moves by a factor set
  by its copies elsewhere (0.7–2.3× by median), and genomes scatter (spread
  0.58 against 0.22). Result: −85 NC replacing the depth, −20 beside it.
  Before building a reassignment method, check its assumptions against the
  reference's structure. A test on one sample against its own assembly
  could not show this.
- **Keep reads competing inside one assembly.** EM within each assembly,
  rebuilt from the saved classes, separates 10 of Gastrointestinal's 19
  missed twin pairs (card 1, oracle 17) and raises the kNN share
  (0.846 → 0.860). The 1/n split per assembly alone separates none. In v0 on
  Gastrointestinal it gains only 1 NC and 4 twin pairs (oracle +14). Those
  twins are the most identical, so Oral decides.
- **v0 is deterministic across machines.** A Mac run (8 threads) reproduced
  the VM's D032 run (32 threads) on every metric, so quick Mac tests compare
  directly with VM runs.
- **Save the intermediate that the expensive step produced.** The
  equivalence classes (0.6–2.9 GB per site) let us diagnose the failure and
  build the next variant without mapping again.
- **An equal NC count can hide churn.** On Skin, the oracle depth leaves
  NC at 194, but it gains 16 genomes and loses 16, and it adds 47
  genome–sample pairs. Compare sets, not only counts, before calling a
  change neutral.

## Per-assembly EM depth (E058, 2026-12-06)

- **Two depths side by side beat either alone.** v0 with the card's depth
  plus per-assembly EM depth gains 16 NC (564 → 580; every site gains).
  Per-assembly EM replacing the card's depth gives −2. The card's depth
  splits a read over every assembly's copy, while the per-assembly depth
  gives each assembly the whole read. So their ratio says in how many
  assemblies a sequence occurs, a property shared by a genome's contigs.
  Most of the kNN gain comes from that ratio alone (card + the per-assembly
  1/n split); EM adds a little, and on Gastrointestinal it alone separates
  twins.
- **The exact-input gate works.** Measuring twin pairs and the kNN
  same-genome share on the exact depth tables, before any VM time, would
  have stopped E057's failed job. Here it ranked the variants correctly:
  beside raised the kNN share by 0.027–0.042 per site and gained 4–7 NC;
  replacing raised it by 0.003–0.014 and gave −2 to +1. Keep the gate for
  every new input.
- **Use the reference's structure for speed.** No read pair is placed
  across assemblies, and each assembly is one block of the reference. One
  parallel task per assembly made the EM exact, deterministic and about 20×
  faster than numpy, in a small standalone Rust tool, with no mapper
  rebuild.
- **A binding iteration cap can be harmless.** Gastrointestinal's EM stops
  at 1,000 iterations, but run to convergence (up to 1,815) its diagnostics
  are equal to four decimals. Check before tuning a cap.

## A learned representation, measured (E059, 2026-12-07)

- **Raw features fail between strains.** On the working depth, 86%
  (Gastrointestinal), 70% (Skin) and 73% (Oral) of raw features' wrong
  kNN neighbours are another genome of the same species. That holds for
  the short-, mid- and long-contig loss classes too, not only for twins.
  Composition cannot see strains (TNF alone finds 0.27–0.42 of the right
  neighbours); only depth separates them.
- **No learned metric of TNF and depth generalises to new species.**
  - Six supervised models in two designs, trained on half a site's species
    and scored on the other half, do not beat raw features.
  - Training labels on every genome's long contigs do not place short
    contigs better either.
  - A representation can only reorganise information the inputs hold.
    Here the missing information is strain-level.
- **Start a ceiling at the baseline.** Metric learning from scratch with
  about 125 training genomes per fold lost to raw features by 0.02–0.06,
  and more capacity lost more. A model that starts as raw features, is
  stopped on held-out species and reports its best test epoch tells
  "nothing to learn" apart from "overfitting".
- **Completing bins is the largest measured headroom, but not with raw
  features.**
  - Perfect recruitment of v0's unbinned contigs into their genome's bin
    would add 69 NC from contigs ≥ 1 kb, and 100 with contigs ≥ 500 bp
    (580 → 680).
  - Recruitment to the nearest bin centre reaches 9–42% precision and
    about +3 NC, because the unbinned contigs near a bin are mostly
    strains or genomes without a bin.
- **Published embedding benchmarks lack the raw baseline.** Yazhini et
  al. (2025) score embeddings with a linear classifier on random contig
  folds and never compare against plain TNF + coverage. Ask for that
  comparison before trusting an embedding claim.
- **Reading papers automatically:** bioRxiv and PMC refuse automated
  fetches (403, CAPTCHA). Europe PMC's REST API
  (`/europepmc/webservices/rest/<PMCID>/fullTextXML`) serves journal full
  texts, and its search finds when a preprint has a journal version.

## Depth from alignment-score ties (E060, 2026-12-09)

- **Alignment scores separate strains only where strains differ.** Depth
  from stock strobealign's SAM, with ties decided by alignment score, gains
  18 NC on Oral, where the missed twins share 82% of their 31-mers. It
  gains nothing on Gastrointestinal, where they share 99.5%. Check a
  mechanism's precondition on each site before choosing where to gate it.
- **A ratio can hide the effect it is meant to show.** The gate asked
  whether the strain *share* of wrong neighbours falls. On Oral it rose
  (73% to 76%), while strain neighbours per contig fell by 9% and the other
  errors by 20%. Gate on absolute error rates.
- **The first gate site can be the least informative one.**
  Gastrointestinal passed the gate with no gain, and the owner nearly
  stopped the experiment there. Oral, the site with the most distinct
  strains, decided it. Put the site where the mechanism should work first,
  or run the decisive site's v0 runs before the expensive confirmation.
- **Accuracy and speed can be the same trade.** The SAM route maps 3–8×
  slower than `--aemb`, because the mapper aligns every tied placement to
  report its score. Those scores are what gain the 18 NC. The fast
  chain-score ties give E058's depth. The slowdown grows with the tie
  sets: smallest on Gastrointestinal (`-M 100`), largest on Skin.
- **A SAM parser in numba keeps up with the mapper.** It reads about 1.8
  million records per second per thread, so streaming the SAM into
  `binner depth` adds 5–24% to the pipe and no BAM is written. Check the
  parser and the EM against plain references first (byte-identical classes,
  the Rust EM's printed values) before any VM time.
- **"At the cap" understates truncation.** strobealign's `-M` counts the
  placements it tried, not the tied ones it kept, so a truncated tie set
  usually ends below the cap. Measure truncation by mapping a slice at a
  higher cap.
- **Timing slices predict the job.** One million pairs per site, mapped
  on 32 threads, estimated Oral at 1.5 hours; it took 1.85.
- **Distinct strains alone did not predict the gain.** Skin's missed twins
  are the most distinct (78% shared 31-mers against Oral's 82%), yet Skin
  gained 5 NC against Oral's 18 (job 4). Skin also has the largest tie
  sets (6.6% of its slice's pairs had more than 100 tied placements),
  which `-M 200` may truncate; this was not measured. Treat a single
  precondition measure as a hint for ordering sites, not as a forecast.

## Selection and candidate surgery (E061, 2026-12-09)

- **Ask what the competing versions differ by.** Every genome that S2's
  integer program won or lost against DAS Tool was an exact marker tie
  between two versions of that genome. Markers cannot rank versions that
  differ only by marker-free contigs, so no marker score, greedy or
  global, can fix those losses.
- **A tie-break in the graph that built the candidates is partly
  circular.** Misfit (members whose edge weight leaves a candidate, plus
  outsiders whose weight enters it) caught foreign contigs of another
  species on Skin. It missed foreign strains on Gastrointestinal, where
  the graph already holds them together. New evidence has to come from
  outside the features that made the clusters.
- **Do not threshold noisy estimates.** Ranking candidates that pass the
  marker NC box first lost on Skin. Versions at 5.6% marker contamination
  were clean in truth, and versions at 4.7% were not. A continuous score
  (DAS Tool's) ranks better than a box near its edges.
- **An objective tie-break must exceed the solver's gap.** S2's 1e-3 ×
  score term sat below HiGHS's default relative gap (1e-4), so ties fell
  to the solver's path. Use exact lexicographic stages, or set the gap to
  zero and check that the tie-break binds.
- **Bound a mechanism with a truth-label oracle before tuning it.** With
  every contig's true label, a nearest-neighbour vote in v0's features
  separated 8 of 30 (Oral) and 6 of 64 (Skin) contaminated mixtures, so
  no split algorithm could reach the +91 truth-cleaning ceiling. That
  ended the search for a better split in one run.
- **Purifying by markers alone makes clean-looking mixtures.** Removing
  duplicated-marker contigs leaves the partner's marker-free contigs, and
  selection then prefers the result (purity −0.04 on GI, −0.17 on Oral).
- **Recursive Leiden on a candidate's subgraph adds nothing** when the
  global grid has already run the same resolutions on the same graph.
- **CAMI's gold-standard contigs are not linked by read pairs.** They end
  where read coverage ends, and 2 × 150 bp reads on 270 bp fragments
  cannot span such a gap. Only 0.01–0.04% of pairs link two contigs, mostly
  across genomes.
- **A holdout site is cheap and worth keeping.** S4 was designed on GI and
  Oral and confirmed on Skin. The NC-first selectors looked neutral or
  good on GI and Oral and failed on Skin.

## Recruitment after selection (E062, 2026-12-10)

- **A recruiter needs a "none of these bins" answer.** Most unbinned
  contigs near a bin belong to genomes without a bin: 2 (GI) to 7 (Oral)
  times the recruitable bp, mostly strains. E059's nearest-centre recruiter
  had no such answer and put 68–82% wrong bp into bins on Oral and Skin.
  Two things gave it one:
  - explicit background components (the pool's non-selected candidates);
  - leave-one-bin-out calibration, in which v0's own bins stand in for
    genomes and every margin becomes a false-accept rate.

  Contigs of 500–999 bp were then recruited at 86–98% precision (by bp).
  Unbinned eligible contigs of 1–5 kb were not: only 2–34% correct, but
  under 2 Mb per site.
- **Find where the ceiling's bp sit before designing the mechanism.** Most
  recruitable bp ≥ 5 kb sat inside non-selected candidates of the same
  genome, a genome split in two by the Leiden grid. Merging whole
  components (fusion) was a larger lever than recruiting contigs one by
  one on GI.
- **Model counts at low coverage, not log depth.** A log-normal depth model
  collapsed at expected read counts below 1, where most columns sit. A
  negative-binomial count model with a profiled contig scale works from
  500 bp.
- **Sub-kilobase contigs carry their genome's depth.** Contigs of 500–999 bp
  deviate from their genome's bin about as much as its members do. They
  belong in recruitment into finished bins, which takes them without
  touching the graph.
- **Shared sequence cannot separate strains.** Anchors from 31-mers shared
  with other samples' assemblies point recruitable short contigs to their
  bin (41 of 50 Mb on Oral). But they also point four times as many bp
  from genomes without a bin to some bin, because strains share sequence.
  Depth stays the only strain signal.
- **The holdout caught what the design sites could not.** Fusion's
  thresholds, chosen on GI and Oral, merged markerless strain components on
  Skin (7 Mb wrong; purity −0.0062 against a 0.005 guard). A per-site
  purity guard and a third site, kept back until the operating point was
  frozen, made that visible.
- **A learned decision beat the generative one on the same evidence.** A
  small classifier trained on v0's own bins with dynamic fragment views
  (CompleteBin's idea, used as augmentation) gained on every site over the
  negative-binomial likelihood (+9 NC, the holdout +5). It cost some
  purity, and its softmax is overconfident on unseen genomes, so its
  calibration is its weak point. This is the first deep-learning gain in
  this repo: a classifier of the run's own bins, where E059's learned
  representations of the same inputs gained nothing.
- **Calibration set by the worst case is conservative.** Site-wide margins
  are set by strain pairs, whose held-out members a sibling bin explains
  with large margins. Per-bin calibration should recruit more for bins
  without a sibling.

## Strain-aware fusion and the learned recruiter (E063, 2026-12-10)

- **Ask what a test refuses, not only what it accepts.** Fusion's "no shared
  marker family" rule refused 14–25 Mb of genuine genome pieces per design
  site, about as much as it fused or more. A marker gene split at a contig
  end is counted on both sides. Fusion by recruitment, allowing two shared families,
  fused them at 96–97% precision.
- **Per-assembly EM depth separates the strains plain depth merges.**
  Wrongly fused strain components had a plain-depth shape of 0.03 (median)
  against the bin, but an EM shape of 0.87. Keeping E062's fusion pairs
  only when the EM shape is ≤ 0.3 removed Skin's strain merges (purity
  +0.0044).
- **A per-contig test can be too strict per component.** R1's depth
  deviance refused most genuine pieces ≥ 5 kb: long contigs have so many
  reads that a small systematic offset is significant. The best component
  alone, summed over the component's bp, was the right evidence.
- **Find what sets a threshold before calibrating in groups.** The
  calibration's false accepts were half distant genomes, not strains.
  95% landed on 5% of bins, those covered in only one to three samples,
  where depth says little. Grouped calibration freed the well-covered bins
  and lost NC, because the genomes still short of NC sit in the poorly
  covered ones.
- **A discriminative choice needs a generative "none".** Softmax
  classifiers of v0's own bins are confident on genomes they never saw.
  Gating the classifier's choice with the likelihood model's agreement and
  depth typicality made it work at a 2% false-accept rate. It then beat the
  likelihood recruiter on NC and purity on every site.
- **Ablate depth before adopting a network.** A linear softmax on the same
  inputs, fragment views and gates matched E062's two-hidden-layer network
  on both design sites, and was better calibrated. The gain came from
  discriminative training on the run's own bins, not from depth. So the
  product needs no deep-learning framework (D042).
- **Open-set scores from image benchmarks did not transfer.** Maximum
  logit and energy ranked worst: the unseen genomes here are close
  relatives, not far-off inputs. The top-two logit gap ranked best.
  Designed strain outliers (a bin's 4-mers at shifted depth, as an extra
  class) added nothing.
- **Port, then check the port against the original.** The per-sample numpy
  softmax reproduced the PyTorch runs on both design sites (188 and 244).
  Training per sample needed a smaller batch (128) to give each model the
  optimizer steps the shared network had; a unit test caught the
  under-training.
- **Heavy runs belong on the VM.** E063 ran its trainings, Oral replays and
  end-to-end runs on the Mac. About 9 hours went to waiting, and the swapping
  (up to 18 GB) made the owner's Mac barely usable. A 32-vCPU Spot VM runs
  them several times faster for a few dollars. Plan those steps as
  self-stopping VM jobs; keep the Mac for code and GI-sized checks.

## A diverse dev site: CAMI II marine (E064, 2026-12-11)

- **M3's mechanisms held on a site none of them saw.** On marine, frozen:
  - recruitment (+8) and the learned recruiter (+9) gained;
  - S4 and union fusion were neutral;
  - nothing failed.

  The default beat SemiBin2 163 to 122 NC. A holdout from another
  environment is the strongest check of over-tuning we have run.
- **A new site can move the weak point, not only the score.**
  - On the human sites the losses were strains, contamination and short
    contigs among genomes reachable from 1 kb.
  - On marine, v0 already recovers 89% of those (163 of 184). Its 813
    misses are fragmented or tiny:
    - 544 genomes need contigs under 500 bp;
    - 47 are reachable only from 500 bp;
    - 201 are under 200 kb (mostly plasmids).
  - Every one of its 343 genomes below 0.01% mean abundance is missed.
- **Count the universe's gap before reading NC.** Marine's perfect bins
  give 775 NC on all contigs but 327 at ≥ 2 kb, and v0 gives 163 and 199.
  A site where most bp sit in short contigs rewards a lower length floor
  far more than better grouping.
- **The open-set problem changes with the site.** Marine's wrong recruits
  are mostly distant genomes without a bin (15 of 22 Mb), not strains. A
  "none of these bins" test must handle many unbinned, fragmented
  outsiders there.
- **Depth in the recruiter bought caution, not genomes, again.** On
  marine the two-hidden-layer network recruited 13% fewer contigs at higher
  precision and lost 3 NC to the linear softmax. Without the likelihood
  gates it accepted nothing at α 0.1, as on Oral. Two kinds of site now
  agree with D042.
- **Recruitment cannot reach genomes that have no bin.** Perfect
  recruitment of every length into the default's bins adds only +102 NC
  over four sites. The fragmented class is 1,096 genomes. Those genomes
  need new bins, built from short contigs.
- **Measure overlap between sites by sequence, not by id.** CAMI renames
  genomes per site. By id, Skin and Oral share 7%; by sequence, 51% of
  Skin's genomes are Oral's. E064's suite rule used ids and kept a
  redundant site, until the owner questioned it.
- **Rules can be revised in the open.** A pre-registered rule that turns out
  mis-specified is revised with its reason, recorded beside the original
  outcome, not silently and not left standing.
- **Novelty barely mattered on marine once abundance is set.** New species
  were recovered at about the rate of known strains (11 of 47 against 136
  of 600). v0 uses no reference, so this is expected, but it is worth
  checking on real data.

- **Check machine families' prices before sizing a job.** Google's billing
  catalog put C3D Spot at $0.0071 per vCPU-hour, against N2's $0.0190.
  - Speed: C3D's AMD Genoa cores are also faster.
  - Requirements: C3D needs gVNIC and pd-balanced disks, so it needed a new
    VM (`dl-binner-c3d`).
  - Quota: it has its own 24-vCPU regional quota, which `regions describe`
    does not list. So 16 vCPUs is its largest shape here.

  Marine's ten samples mapped through `binner depth` in 1.6 hours on
  c3d-highmem-16, for about $0.40.
- **A closed SSH session can kill a job's snap commands.**
  - The cause: an SSH session starts the user's systemd manager, and snap
    commands the job launches meanwhile (`gcloud` is a snap) run in that
    manager's scopes. When the last session closes, the manager stops and
    sends them SIGTERM.
  - What it cost: a 5 GB read upload died mid-way.
  - The fix: the runner now enables lingering for the job user. The previous
    boot's journal (`journalctl -b -1`) showed the cause within minutes. The
    first guess, a snap refresh, was wrong.
- **CAMI's archive tarballs list a file twice, once as a link.** Stream each
  tarball once, check its MD5 while extracting, let a later member supersede
  an earlier one, and skip link members.
- **Test a job's shell plumbing locally before the VM.** Four of E064's job
  starts failed within two minutes on plumbing:
  - `timeout` cannot run a shell function;
  - a copy into a missing folder;
  - an input that a step did not need;
  - an old folder on the boot disk.

  Each cost cents, but each cost a round trip. A ten-line local harness of
  the step wrapper would have caught the first.
- **Single-threaded table code becomes the bottleneck at marine's size.**
  `binner depth merge` took 10 minutes for 18 million contigs. The ten
  samples' mapping took 95 minutes.

## Fragmented genomes and the virtual co-assembly (E065, 2026-12-12)

- **Ask whether a loss class is real before building for it.** E064's largest
  class, genomes that need contigs under 500 bp (1,096 on four sites), was
  almost entirely a property of the benchmark.
  - A gold-standard assembly keeps every read-covered fragment, and AMBER
    sizes a genome by its assembled bp. A genome at 1x is then a full
    target with a third of it never sequenced.
  - Contigs ≥ 500 bp hold 90% of a genome's assembled bp from about 2.8x,
    where 92% of it is covered. So a genome that needs shorter contigs
    cannot be near-complete in any real sense. None of the 552 on the human
    sites had 90% of its genome sequenced, and 9 of marine's 544.
  - Report a *real* count beside NC: genomes whose recovered copy holds 90%
    of the whole genome (TaxVAMB's "HQ genomes" against "HQ assemblies").
- **Coverage can be read from contig lengths.** On gold-standard assemblies
  the mean contig is F(e^a − 1)/a long at fragment coverage a (Lander and
  Waterman). It needs no mapping, and marine's reference positions confirm
  it. Depth misleads here, because near-identical strains share reads.
- **Short contigs of one sample hold little signal, whatever reads them.** On
  Oral, 17% of a 150–299 bp contig's nearest neighbours share its genome
  (37% at 300–499 bp, 54% at 500–999 bp). With perfect labels on every
  neighbour, 6 of 346 such genomes would become NC. No encoder of the same
  inputs can change that.
- **An oracle bounds only its own kind of method.** Perfect genome models
  scored below plain neighbour votes (and below v0 itself at first), because
  strains share reads locus by locus and one genome's contigs do not share
  one depth profile. Check an "upper bound" against the method it should
  bound.
- **When a sample lacks the evidence, look for it in the other samples.** A
  shallow genome breaks at different random places in each sample, so other
  samples' contigs span its gaps. Exact, unambiguous overlaps link them: no
  depth, no composition, no reference.
  - Perfect linking raises marine's reachable genomes from 172 to 417.
  - On Oral, pooled bins recover copies at 0.8–2.6x coverage at 90–99%
    completeness and 98–100% purity.
  - The same second pass without links gained nothing on GI.
- **Ambiguity is the strain test.** An assembler would have merged two
  overlapping contigs of one genome in one sample. So two contigs of one
  sample that reach over the same end mean a strain or a repeat. Refusing
  those ends keeps 92–96% of links within one genome, on strain-rich sites.
- **A virtual co-assembly is also cheap.** Merging ten samples' contigs
  shrinks Oral's graph from 542,000 nodes to 129,000. Alone, it beats
  SemiBin2 on GI (170 against 153 NC) and Oral (211 against 156).
  Per-sample graphs still separate strains better, so the two are joined per
  sample by marker quality. Filling gaps only gains less.
- **Run the cheap form of an arm first.** The first pooled pass on Oral put
  every piece ≥ 1 kb in the graph and took 57 minutes. Leaving out short
  single contigs, which carry no cross-sample evidence, took 10 and gained
  the same.
- **Check a job's inputs with the smallest site first.** Two arms failed after
  10–40 VM minutes on plumbing (a marker folder, an edge case at exactly
  500 bp) that GI alone would have shown in two. And the Mac is not for
  all-against-all searches: one drove the owner's machine to a load of 220.

## The virtual co-assembly on real assemblies (E066, 2026-12-16)

- **Gold-standard contigs overstate what binning can reach, by three to four
  times.** The same reads, genomes and samples, assembled per sample by MEGAHIT,
  give D043 60 NC on Oral (244 on the gold standard) and 55 on marine (163).
  Most of the loss is in assembly: half of a sample's assembled bp is in contigs
  under 1 kb. A mechanism can win on gold-standard contigs and do nothing on real
  ones: exact linking gained 136 NC on marine's gold standard and none on its
  real assembly. Check every design on a real-assembly site too.
- **CAMI II's reads are noisy, and contigs inherit it.** The reads differ from
  their source at 3.2% of bases (errors in low-quality bases and late cycles).
  MEGAHIT's contigs carry about 1% errors below 10x, in clusters. Two contigs of
  one genome from two samples differ at about 2%, almost all substitutions, and
  their errors are independent. Fewer than one overlap in ten is exact. Modern
  Illumina data would be cleaner, so never fix a tolerance from this benchmark.
- **Calibrate a tolerance from the run's own data.** The 10th percentile of the
  divergence of cross-sample containments is 0 on error-free contigs (25–35% of
  them exact) and 0.7–1.0% on CAMI II's real assemblies. A tolerance of A times
  that percentile fits both, and leaves the gold-standard sites' bins unchanged.
- **On real assemblies the own-sample rule fires at graph branch points.**
  MEGAHIT's contigs overlap their graph neighbours (median 121 bp), so 88% of
  Oral's blocked ends were blocked by their own sample, not by strains. Letting
  own-sample contigs only vote, with links across samples only, gained 3 NC.
- **Sequence alone cannot tell two copies of a genome from two strains on noisy
  contigs** (AUC 0.73–0.83). On Oral, 21–27% of accepted links at 1–3% joined
  two genomes. Yet bins got purer, because a pooled version replaces a sample's
  bin only when its marker quality is at least as good: selection absorbs the
  linker's mistakes. Judge a linker by its bins, not its pieces; the subsets'
  piece purity looked worse than the bins turned out.
- **More tolerance made the pass faster.** Fewer, longer pieces shrink the
  graph: Oral's pass took 18 minutes at A = 8 and 46 with exact linking. On
  marine, exact linking left about 4.3 million short pieces, and Leiden had not
  finished after 4.4 hours.
- **A diagnosis on a few samples predicted the full sites.** Two Oral and four
  marine samples already showed that exact linking reaches almost nothing and
  that an oracle has room. They cost under $1 and decided whether to finish the
  other 16 assemblies.

## Where real assemblies lose genomes (E067, 2026-12-17)

- **On a real assembly the lost genomes sit in bins that are both mixed and incomplete.**
  Cleaning alone recovers 14 of Oral's 51 lost real genomes, completing alone 9, both 40.
  Merging split bins recovers none. Measure mechanisms in combination before dismissing one.
- **The mixing is mostly other species, not strains.** 25 of 49 partners are another genus,
  15 the same genus, 9 the same species: unlike the gold standard (E059). Chimeric contigs
  add little (2.8 of 72 Mbp foreign).
- **Real assemblies hide mixing from markers.** Copies that are 90% assembled score 52–72%
  marker completeness, so a merged genome adds markers without duplicating them; v0's
  estimate flags 3 of 21 mixed bins. Selection by markers can prefer the merged version.
- **Graph neighbours inside one sample are not the same genome often enough** (66–84% of
  exact end overlaps), so propagating bins along them adds mostly wrong bp.
- **A self-supervised contrastive encoder does not beat v0's features on real contigs either**
  (kNN same-genome share 0.882 against 0.899). With E059, two designs and two contig regimes
  agree: a representation learned from TNF and depth reorganises what they hold.
- **The tolerant linker is limited by precision.** More tolerance finds more overlaps but
  fewer clean pieces; better link decisions, not more links, are the lever.

## A learned linker, measured (E068, 2026-12-17)

- **A better classifier is not a better linker.** On Oral's real assembly, gradient boosting
  on alignment, geometry, context, depth and composition separates one genome from two at
  AUC 0.85 (divergence 0.74), yet its links make no more genomes reachable with clean pieces
  (117 against 116). Pieces are connected components: they need about 99% right links (1%
  of the wrong candidates added to perfect decisions costs 10 of 139 genomes). Before
  building a classifier whose output is chained, measure the precision the chain needs.
- **Bound the decision and the search separately.** Perfect decisions on the linker's own
  candidates reach 147 genomes (132 within the default's tolerance), above the minimap2
  oracle's 143: the search finds enough, and every loss is in deciding.
- **The linker's wrong candidates are strains** (76% one species, 20% one genus). Same-genus
  pairs are separable (AUC 0.94–0.97 above 300 bp); strains are not (0.75–0.84), because
  only depth across samples tells them apart and a short contig's depth is a few reads.
  Evidence pooled over a whole piece would be the way to more precision.
- **Depth across samples is the strongest per-pair evidence; composition adds nothing to
  it** (AUC 0.786 → 0.852 → 0.853 as depth and then 4-mers are added). The decision is
  non-linear: logistic regression on the same features scores 0.748.
- **Labels from v0's own bins are not truth for contigs outside them.** Overlaps between
  contigs of bins matched across samples join one genome 65% of the time (bins hold strains
  and contaminants), and their contigs are long (median 2.3 kb against 0.4 kb). A model
  trained on them scored below divergence (AUC 0.63). E063's recruiter could learn from its
  bins because it scored contigs against the bins themselves.
- **The ambiguity test is both the guard and the cost.** It keeps the default's pieces as
  clean as they are (vetoing every wrong link of the default reaches only 120), and with
  perfect decisions it still blocks 8–14 genomes.
- **A pre-registered gate saved days.** The offline oracle (about 3.5 hours of the Mac, no
  cloud cost) stopped a truth-free model and two VM steps that would have failed.

## Reference-assisted separation of mixed bins (E069, 2026-12-18)

- **Use noisy labels after selection, not before.** Splitting finished bins by label needs
  only each bin's majority label to be right. Candidates built from labels need every
  genome's label to be coherent. With Metabuli's labels on Oral's real assembly the split
  gave +7 NC and lost none, while species candidates gave −1 (+8 with perfect labels).
- **On real data, act at genus, not species.** Metabuli spreads one genome's contigs over
  the GTDB species that split an NCBI species (1,652 species names for 236 true species), so
  a species split cuts genomes (71 NC against 73). Genus labels cover 98% of bp and are
  98–99% consistent, and genus splits match the perfect-label ceiling (80 against 79).
- **The gold standard favoured the mechanism that fails on real assemblies.** Species
  candidates won on all three gold sites (D034–D035) and lost on the real assembly. The
  real-assembly tier (D046) caught it.
- **A label split fails on novel genomes, not mixtures.** Every genome it lost on marine's real
  assembly sat in a nearly pure bin; its contigs scattered over 9–38 genera, and the split
  took away 10–13% of the genome. A mixture's partner carries one label; a novel genome's
  scatter carries dozens. Real samples hold more novel genomes than CAMI II.
- **A pretrained species-aware DNA model holds about what 4-mers hold.** Next to depth,
  DNABERT-S raised the kNN same-genome share by 0.003 (0.004 on 1–2.5 kb contigs) and costs
  about 70 CPU-hours per site. Çelikkanat et al.'s result carries over to real contigs. Deep
  learning on DNA is more promising for refining labels than for composition.
- **Write the threshold for an unplanned check before its result.** Marine's gold standard
  was not in E069's rule. Its threshold went into the note before the job ran.
- **Use only `scripts/gcp.sh gcloud` on the Mac.** A Homebrew `gcloud` on the PATH hung
  mid-download and left a partial file whose MD5 was wrong. In zsh, `$VAR:x` applies a
  modifier, so write `${VAR}:` in step strings.

## A real human-gut cohort scored with CheckM2 (E070, 2026-12-19)

- **The CAMI tiers did not predict real reads.** On eight real NovaSeq gut samples SemiBin2
  gets 265 NC against the default's 221, after the default led by 72–78% on CAMI II's gold
  standard and real assemblies. Our SemiBin2 matches Han et al.'s per-sample yield (33.1
  against 32.6), so the baseline is not the cause. Keep a real cohort in every decision.
- **Real genomes vary within themselves; CAMI II's simulated coverage does not.** In the 178
  genomes both binners recover, 14% of the bp lies more than 0.3 from its genome's median log
  depth. v0's depth-heavy features (`depth_weight` 4) cut such parts off: for 51 of 58
  genomes SemiBin2 completes and we leave incomplete, no candidate in v0's pool (96 Leiden
  runs) is NC; the best reach about 82% at 0.6% contamination. The missing contigs are long
  and atypical in depth and GC, and 79% carry the genome's genus.
- **A learned representation can matter where E044 and E067 said it did not.** Both measured
  on CAMI II, where within-genome variation is absent. SemiBin2's learned clustering alone
  (no marker reclustering) gets 244 against 221. A probe must be run on data that holds the
  variation the model is meant to learn.
- **Find the stage of a loss with the pool, not the bins.** Scoring the closest pool
  candidates of each lost genome with the same evaluator (`cand70.py`) separated selection
  errors (19 of 87) from clustering losses (68) in one 20-minute job.
- **CheckM2 cannot see contamination on contigs without its marker genes.** Contigs SemiBin2
  adds to our incomplete genomes carry another genus in 14% of their bp, against 0.4% in our
  bins. An independent label source bounds that part; truth tiers guard it.
- **The pooled pass needs shared strains.** Across unrelated people it adds no NC (MQ +16,
  Q +7.7) at 2.2 times the time. Its calibrated tolerance fell to 1.5% (10th percentile of
  contained overlaps 0.19%, against 0.99% on CAMI II Oral): modern reads have about five
  times less noise, and the calibration followed.
- **Human gut is well covered by GTDB R226** (98.9% of binned bp has a genus, median species
  score 0.86), so the genus split's novel-genome risk barely shows there (1 of 10 NC bins
  it cost). Habitats far from the reference are still untested on real reads.
- **Getting public reads onto Google Cloud:** EBI's HTTPS and FTP throttle or corrupt
  transfers to the VM; NCBI's SRA mirror on AWS (`sra-pub-run-odp`, `fasterq-dump`) worked,
  checked against ENA's base counts.
- **Scripts that write bins to FASTA must allow shared contigs.** Two scripts kept a contig
  shared by two bins (or candidates) in only one file; CheckM2 then skipped an emptied bin and
  skani found almost no overlap between arms. Map each contig to every bin that holds it, and
  stop if the evaluator returns fewer rows than inputs.

## A learned representation for real cohorts (E071, 2026-12-21)

- **In a cohort of different people, depth in other samples varies along a genome; depth in the
  genome's own sample does not much.** The contigs v0 missed were lower than their genome in
  the other people's samples (median −0.31 in log depth) and out of line in profile (70% against
  17%), and close in their own sample. CAMI II's samples share strains, so it never showed this,
  and v0's `depth_weight` 4 with every sample alike was tuned there.
- **A learned embedding fixes it inside v0; a reweighting only partly.** On three samples the
  own-sample reweighting matched SemiBin2 (110 NC), but on all eight it gained NC while losing
  MQ and Q (276, MQ 462). SemiBin2-style contrastive training (halves of a contig as positives,
  random pairs as negatives) gave 124 on the three and 312 on all eight (SemiBin2 265, default
  221), ahead in every sample, MQ and Q not lower.
- **Our pipeline after the embedding beats SemiBin2's.** v0's graph, Leiden grid, DAS Tool
  selection and recruitment on SemiBin2's own embedding gave 116 against SemiBin2's 111 (and 104
  before its reclustering). Embedding contigs from 1 kb instead of 2.5 kb added 6 NC, 15 MQ.
- **Reimplement a baseline exactly, and test the inputs, not just the result.** The first copy of
  SemiBin2's training missed one scaling of depth (each column / ceil(mean / 100) x 100) and lost
  20 NC. Feeding our inputs through SemiBin2's own saved model and matching its embedding
  (9e-7) proved the fix before more VM time.
- **A probe subset can shift a baseline:** v0 z-scores each depth column over the contigs it
  reads, so binning three samples weights the five absent samples' columns differently (86 NC
  against 93 on the full input). Compare arms on the same input; confirm effects on the full set.
- **Neighbourhood purity predicted the direction, not the size.** kNN shares ranked the
  reweighting above SemiBin2's input space; binning ranked the learned embedding first.
- **Cost:** SemiBin2's training recipe (4 million random pairs per epoch, 15 epochs) takes about
  100 minutes per sample with eight trainings sharing 16 vCPUs; it is the slow part, not v0.
- **A gain on real people need not show on CAMI II, and the guard must allow for it.** The
  encoder adds 91 NC on the cohort and nothing on CAMI II's real assemblies (Oral 73 = 73,
  marine 88 against 90), whose samples share their strains. Judging it by CAMI would have
  dropped the largest gain this repo has measured.
- **Move a winning prototype into the product together with its speed fix.** Porting the slow
  recipe first and speeding it later would validate the same change twice on the VM.

## The encoder as a product stage (E072, 2026-12-22)

- **The encoder's quality follows the pairs it sees.** On three cohort samples E071's recipe
  (60 M pairs per sample) gave 125 NC; a quarter of the pairs gave 112–118, a tenth 92–115,
  whether we cut negatives, epochs or batch size. Fewer steps with the same pairs lost a little
  more. Undertrained models also varied more between seeds (8–10 NC). Speed must come from more
  pairs per unit of compute (in-batch negatives), not from fewer pairs.
- **A sample's own model matters.** One model trained on all samples' contigs lost badly (64–86
  against 125), even with as many steps.
- **On the embedding, NC bins come from low Leiden resolutions.** Resolution 1 supplied 82 of A0's
  123 NC bins from Leiden, 5 supplied 29, and 70–110 none; dropping them cut Leiden time by 40%
  at no loss (124 and 122 on the probe with two seeds, 309 on the cohort).
- **Make long stages resumable before running them on Spot.** Three reclaims in 24 hours cost
  hours until trainings were cached by their inputs with per-epoch checkpoints synced to the
  bucket; then a reclaim costs one epoch.
- **Copy inputs to disk before a long pipe.** Streaming reads from the bucket into the mapper
  broke once after a minute and failed a whole job step; a copy can be retried, a pipe cannot.
- **Split threads by the work, not by the count of tasks.** Ten trainings on 16 vCPUs got one
  thread each and left six idle.
- **A product port can sit a few NC from the prototype by chance.** The same recipe through the
  product gave 307–309 against E071's 312; two Leiden grids on one embedding differ by 2, and
  two seeds by 2 on three samples. Rules need a tolerance that covers this spread.

## A stronger, faster encoder (E073, 2026-12-23)

- **In-batch negatives buy the same encoder for far less training.** With each batch's other
  contigs as negatives (NT-Xent, 1,024 contigs, temperature 0.1), one model matched E071's
  recipe on three cohort samples (125–128 NC against 125) at a sixth to a twelfth of its CPU
  time. E072's lesson holds: quality follows the pairs seen, and in-batch training sees far
  more of them per step.
- **Ensembles of encoders help through the candidate pool, not by concatenation.** Two models
  with one graph and Leiden grid each, all clusters in one pool, beat the same two models
  concatenated in all three pairs measured (+1, +3, +9 NC); concat was noisy (123 and 129).
  The union of two models' NC genomes is larger than what selection picks.
- **Validating on the samples that chose the arm inflates the gain.** The probe's three
  samples gave +14 NC on the cohort, the five held-out samples +2; the validation reused the
  probe's seeds and inputs, so the choice's luck carried over. A recovery rule should ask for
  its gain on held-out samples and validate with new seeds.
- **NC gains with flat Q are crossings of the 90% line.** On the probe samples NC rose by 14
  while Q moved by 0.3. For small effects Q (and MQ) is the steadier measure.
- **Train many small models, one thread each, on all vCPUs.** Sixteen single-thread trainings
  kept 16 vCPUs busy; Oral's run fell from 142 to 55 minutes.

## Where dl_binner ended

All numbers use dl_binner's own metrics, which are **not comparable with the
AMBER-style NC counts used here**:

- **R95:** recovered reference bp in each genome's best bin of at least 200 kb
  and at least 95% purity, over the full reference bp.
- **T90:** roughly, genomes recovered to 90%.

**CAMI II Oral, pooled gold-standard assembly, 10-sample depth (no GLM):**

| Output | R95 | T90 | single-contig T90 | multi-contig T90 |
| --- | ---: | ---: | ---: | ---: |
| E040 taxonomy post (best) | 35.29% | 218 | 162 | 56 |
| E032 post (best without taxonomy) | 34.38% | 219 | 162 | 57 |
| E042 whole-anchor completion | 32.70% | 223 | 108 | 65 |
| SemiBin2 2.6.1, native | 22.75% | 150 | 31 | 73 genuinely fragment-required (119 nominal) |
| E043 learned arm | 23.41% | 173 | 152 | 20 |
| Truth-assisted pick from E043's bank (not attainable) | 35.82% | 235 | — | 73 |

On Oral our lead came from single-contig genomes. A gold-standard assembly has
many of them, and our pipeline kept long contigs whole. SemiBin2 recovered far
more fragmented genomes. Truth-assisted packing of SemiBin2 bins with ours rose
from 68 to 90 fragment-required genomes, so its bins are complementary to ours
(`docs/evidence/2026-11-26-audit-review.md`).

**E009, CAMI III toy gut subject 1:** one MEGAHIT assembly of sample 0, with depth
from ten samples. The best result was E031 + E023 at 10.61% R95 and 10 T90
(GLM off). SemiBin2 and MetaBAT2 reached 7.7% and 8.5% R95. This dataset is
**assembly-limited**: only 18.5% of reference bp is assembled, and at most 17 of
156 genomes could reach T90 at all. Binning headroom was about 8 Mb and 7
genomes, so a breakthrough could not show there.

## What helped (worth rebuilding, cleanly)

| Idea | Experiments | Evidence and caveats |
| --- | --- | --- |
| Single-copy marker genes to build and select bins | E011–E013, E022, E023, E032 | Marker-informed construction and selection carried most real gains. E032's selection gave a large Oral gain, mostly by keeping intact long contigs eligible as bins. |
| Density-adaptive, marker-informed bin construction | E023 | Part of the best E009 result (with E031). Design: `experiments/E023-adaptive-density-bins/design.md`, code: `src/dl_binner/density/`. |
| Bootstrap-preserving contrastive learning | E016, E031 | Positive-only online/target multiview learning (E016), extended by E031. The best E009 learner. Code: `src/dl_binner/multiview/`, `src/dl_binner/bootstrap/`. |
| Taxonomy as an extra signal | E035–E040 | +0.16 pp on E009 and +0.91 pp R95 on Oral. Small gains for a large index (170 GB Metabuli GTDB). Reference overlap with CAMI genomes makes any result "reference-assisted". The index was deleted on 2026-11-26. |
| Measured multi-sample depth | E024 | Real ten-sample Oral depth replaced simulated coverage and was used from then on. |

## What did not help (as tried)

These results are scoped to how they were tried and to the two dev datasets; they
do not prove an idea is bad in general.

| Idea | Experiments | Outcome |
| --- | --- | --- |
| Frozen DNABERT-S genome-language-model embeddings | E002, E003, E021 | No support for inclusion under the pre-set criterion. CPU extraction was too costly at full scale. The hybrid gave a mixed result on E009 only. |
| Reconstruction loss in the learner | E014, E015 | Mixed; it did not earn its runtime. |
| Window/context attention tokens | E019, E020 | Mixed (MODIFY), never promoted. |
| Vote-led recruitment | E018 | Abandoned. |
| Many downstream grouping/recruitment variants | E017, E025–E030, E039, E041, E042 | Each MODIFY, mostly within ±0.3 pp. Small gains on the same data are within tuning noise. |
| BAM-derived multiscale information | E033 | Bundle abandoned. |
| Genome graph and pooled physical links | E034–E036 | Small or no gains, not promoted. |
| Learned whole-bin purity scorer + competitive assignment | E043 | Calibration from isolate genomes did not transfer to real community bins (pass rates 38–56% across predicted 0.05–0.94 on E009). The utility then left most DNA unassigned. Learned scorer dropped. |

## Research-process lessons

- **Check discrimination before building on a learned score.** Measure AUC on
  real retained candidates, not only calibration on held-out training-like
  episodes (E043).
- **Quantify headroom before choosing a dev dataset.** Measure the assembly
  ceiling and what the best existing tools reach (E009).
- **Locate the gap against strong tools on the hard sub-problem** before
  inventing mechanisms. Here the hard sub-problem was fragmented genomes, by
  length stratum.
- **Change data when the dev data are exhausted.** Reusing two datasets for 35
  experiments turned small gains into noise and left no untouched confirmation.
- **Rigor must be cheap.** Frozen protocols, source byte-locks, admission
  receipts and per-run launchers made every run safe but slow. Two E043 launches
  were refused only because a documentation file had changed. Prefer automated
  guards (the sealed test ledger, run log, lockfile) over paperwork.
- **The product package grew one subpackage per experiment.** That reached
  14,700 lines over 17 folders, plus 75,800 lines of per-experiment scripts.
  Keep one code path per idea and delete losers.
- **Prefer established, simple mechanisms first** (marker-scored selection as
  in DAS Tool/Binette/SemiBin2), then bespoke learned components.

## Benchmark and data lessons (including the thesis)

- **Gold-standard assemblies reward keeping long contigs intact.** Report
  single-contig and multi-contig genomes separately.
- **Single-sample assemblies cap recovery.** Multi-sample protocols raise the
  ceiling: per-sample assemblies with multi-split binning, or all samples mapped
  to each assembly.
- **How depth is produced is an experimental variable.** In the thesis,
  multi-assembly mapping (MAM: every sample mapped to each sample's assembly)
  won 66% of per-genome contests against concatenated-reference mapping (CS).
  Mapping to a concatenated reference kept only 0.627 of same-sample depth.
  MetaBAT2 on multi-split Oral reaches 121 NC at ≥ 2 kb from strobealign
  `--aemb` mean depth but 98 from `jgi_summarize_bam_contig_depths` (mean
  and variance), against 72 published; report the depth route with every
  number (E047).
- **CheckM2 tiers flatter some tools more than others.** The thesis found
  12.6–32.6% false-discovery rates across tools. Use truth where it exists, and
  for real data use CheckM2 with care.
- **Larger ensemble inputs can lower quality.** Selection can favour
  proxy-scoring errors.
- **Published CAMI II numbers need their protocol attached.**
  - Most counts sit only in figures.
  - The papers differ in scored universe (all contigs against contigs
    > 2 kb), evaluator and counting.
  - The same tool on the same site can differ two-fold between papers, so
    compare only within one protocol ([benchmarks.md](benchmarks.md), D023).
- **Size genomes per sample in multi-split scoring.** If a genome's size is
  summed over every sample's assembly, no per-sample bin can reach 90%.
- **Validate the harness with several tools, and pick which ones calibrate.**
  On multi-split Oral, SemiBin2 and VAMB land within 3% and 9% of TaxVAMB's
  numbers, but MetaBAT2 lands 68% above its published 72. One tool's miss can
  be its own setup; two architectures agreeing show the data and scoring are
  right (E046, 2026-11-29).
- **Plan every tool's inputs before downloading reads.** SemiBin2 without BAMs
  needs strobealign `--aemb` depth on its split contigs (halves `_1` and `_2`,
  at least 5 samples). Step 5 kept whole-contig depth only, so the dev sites'
  reads must be downloaded again (E046).
- **CAMI human sites overlap.** CAMI II Skin shares 313 of its 610 genomes
  exactly with Oral, and the body sites share a source genome pool. Treat sites
  as different samples and communities, not unseen genomes.
- **Reference databases overlap benchmarks.** Classifier databases (GTDB) and
  pretrained models can contain benchmark genomes. Record this as a limitation.

## Engineering and cloud lessons

- **Intel Mac.** PyPI stops at PyTorch 2.2.2 for Intel Macs, but conda-forge
  has 2.14 for osx-64. Free disk on the Mac is scarce.
- **Snap-packaged gcloud cannot run during shutdown.** A job that uploads its
  logs on the way down must use another client (curl with the metadata-server
  token), or stop its command before the scheduled power-off (2026-11-28).
- **CAMI's Swift store refuses byte ranges on whole read files** (HTTP 401).
  Fetch the 1 GiB segments named in `x-object-manifest` instead, and check
  each one's MD5 (its ETag). Listing the segment container under that prefix
  gives every segment's name, size and MD5 in one request.
- **CAMI listings stop at 8,192 objects.** Oral and Airways hold more, so a
  single listing silently misses samples; page with `marker` (2026-11-28).
- **Read CAMI's truth by the right column.** In `gsa_mapping.tsv` the contig id
  is `#anonymous_contig_id`; its `contig_id` column is the source genome's
  accession. The anonymous ids are already sample-prefixed (`S6C123`), so
  multi-split concatenations need no renaming (separator `C`).
- **Mapping was never the expensive part.** strobealign 0.20 `--aemb` maps one
  CAMI II sample in 1–3 minutes on 32 vCPUs. E024's 42 minutes came from SAM
  output, an older strobealign and 8 e2 vCPUs. Downloading now sets the pace:
  CAMI gives one client about 9–14 MB/s however the work is split, and three
  samples at once were no faster than one (step 5, 2026-11-28). Size the VM
  for mapping to just keep up with downloads.
  SemiBin2's split-contig mapping (`--aemb -R 6`, 1–6 million halves) is 2–4
  times slower: 2–13 minutes per sample on 16 vCPUs with two samples at once,
  still shorter than each sample's 15–44 minute download (E047, 2026-11-30).
- **Fetch big public archives with many parallel ranges, and unpack in
  parallel** (E055, 2026-12-05). Metabuli's 320 GB GTDB archive on AWS S3
  (us-east-1), fetched from our us-central1 VM:
  - one connection gave about 30 MB/s;
  - `s5cmd cat --concurrency 16` (parts written in order to a pipe) stalled
    at about 1 MB/s with one core busy;
  - `aria2c` with 32 connections over two host names of the same bucket
    averaged 358 MiB/s, about 14 minutes.
  - Then `pigz -dc | tar -x` unpacked at only about 120 MB/s, because gzip
    decompression is single-threaded in pigz. `rapidgzip -P 32`
    (conda-forge) decompresses one gzip stream in parallel; use it next time.
  - Downloading to a file first needs room for the archive and its contents
    (698 GB here). Measure the rate in the first minutes and stop a job that
    cannot finish within its budget.
- **A gold-standard assembly holds fewer genomes than the sample.** Only
  genomes that assembled appear: CAMI II Oral sample 6 has 89, while Kim et
  al. count a median of 179 reference genomes per Oral sample. Check the
  truth before choosing a target for a dev loop.
- **Know the ceiling before reading a score.** Perfect bins on multi-split
  Oral reach 758 NC on all contigs but only 516 at ≥ 2 kb, because
  fragmented genomes fall under the 200 kb bin floor once short contigs are
  dropped. A count means little without its dataset's ceiling (2026-11-29).
- **A ≥ 2 kb score is easier, not better.** Contigs under 2 kb hold 43% of
  assembled bp on multi-split Oral (29% under 1 kb), 24% on Skin and 13% on
  GI. Every tool so far scores the same or more NC at ≥ 2 kb, because short
  contigs it misses or misplaces no longer count against completeness or
  purity, even though the ceiling is lower. The gap is largest for tools that
  bin only long contigs: VAMB (≥ 2 kb only) scores 13 on all contigs and 23 at
  ≥ 2 kb on the Skin MAM target (E047). Keep short contigs in the headline
  and in our binner; tune the length cut-off last (D025).
- **Deep-learning binners on CPU are bound by single-threaded Python.**
  SemiBin2's training builds each batch item by item, and neither it nor VAMB
  gets faster beyond 2–4 threads; 32 threads made SemiBin2 slower (187 s per
  epoch, mostly kernel time). Run samples in parallel with a few threads each
  (E046, 2026-11-29), and run sites in parallel too: in E047 three SemiBin2
  sites one after another left the 32-vCPU VM running only one SemiBin2 for
  4.7 hours.
- **GPUs on Google Cloud can be out of stock for hours.** No on-demand T4
  was free in us-central1-a for over 3 hours on 2026-11-29 or on 2026-12-02
  (18 tries). The one Spot T4 we got was preempted 30 seconds into the job.
  A stockout leaves a job waiting with nothing to show. Plan a GPU job with a
  CPU route, or for a zone with GPUs, and don't hold a milestone on one
  (E048, D027). gcloud cannot set zero accelerators; removing a GPU needs the
  Compute API's `setMachineResources` with an empty list.
- **Spot capacity can vanish from one zone for hours** (E066, 2026-12-16).
  C3D Spot in us-central1-a was reclaimed every 25–30 minutes for four hours,
  shorter than one assembly, and later a c3d-highmem-16 had no capacity at all
  in us-central1-f. Keep jobs restartable step by step, relaunch automatically
  after a preemption, and keep a second VM in another zone (a machine-image copy
  works; re-pin its SSH host keys after its first boot). Check prices in the
  billing catalog before switching families: per vCPU C3D Spot is about half the
  price of C2D, N2D, E2 or T2D, and T2D cost 2.5 times as much per assembly.
- **Pin NVIDIA driver parts to one version.** `ubuntu-drivers install
  --gpgpu` picked version 595 one hour and 620 the next. It can also install
  the open kernel-module variant (`...-server-open`). Derive the kernel
  module and `nvidia-utils` from the installed library version and reload
  the module, or nvidia-smi fails with a version mismatch (E048).
- **`git push` can hang on the Mac's Keychain.** If the login keychain is
  locked or a prompt is pending, `git credential-osxkeychain get` waits
  forever without output (2026-12-03). The `gh` CLI has its own token, so a
  one-off push works:
  `git -c credential.helper= -c 'credential.helper=!gh auth git-credential' push`.
- **Unattended upgrades kill long jobs.** Ubuntu's unattended-upgrades and
  needrestart restarted a running service mid-run (E043). Mask the apt timers
  for the boot before unattended science.
- **Idle disks were the main standing cost.** Three disks cost about $2.75/day
  while the VM was stopped. Delete working disks after archiving what matters.
- **Unwatched VMs need a self-stop.** An unattended VM job needs an automatic
  stop on exit or crash, plus a maximum-runtime fallback.
- **Isolate conflicting libraries.** Keep native libraries that conflict (for
  example two OpenMP runtimes) in separate processes or environments.
- **Pin the whole Python runtime.** Pin Python versions for anything
  hash-sensitive, and set `PYTHONNOUSERSITE=1` so user-site packages cannot leak
  into tool environments.
- **macOS blocks gcloud's `gcloud-crc32c` helper** (unsigned). Each
  download then shows a dialog and fails on objects that carry only a
  CRC32C. `scripts/gcp.sh` turns the helper off and runs gcloud on a Python
  with `google-crc32c` (E057, docs/cloud.md).
- **A bare VM has no `ar` or compilers.** Build native code with
  conda-forge's toolchain through `pixi exec`, and name CC, CXX and AR,
  since `pixi exec` does not activate. Never pass quoted shell code
  through `gcp.sh run`; put it in a script (E057).

## Assets kept

- **Archive bucket.** Every experiment's evidence archive is in
  `gs://dl-binner-archive-167650584170/e0NN/`. `keep-20261126/` holds:
  - the E009 MEGAHIT assembly and 10-sample depth;
  - the Oral 10-sample combined depth;
  - the Oral marker-gene calls;
  - the E009 and Oral marker evidence.

  Its `README.txt` and `SHA256SUMS` describe the contents.
- **Local, in `../dl_binner/artifacts/`.** On 2026-12-02, at the owner's
  request, 30 artifact folders were deleted to free disk space (70 GB → 25
  GB). Their evidence archives are in the bucket under `e0NN/`, so nothing
  was lost. Kept:
  - The E043 candidate banks (`e043-competitive-genome-assignment/`).
  - The E040 SemiBin2 and taxonomy outputs.
  - The Oral GSA inputs (`e014-multiview-reconstruction/`).
  - The E009 assembly (`e009-gcp-review/`).
- **Code.** `../dl_binner/src/dl_binner/`.
  - The best pipeline is E027 features → E031 learner → E023 grouping → E032
    selection.
  - [plan.md](plan.md) lists what to rebuild.

## A contig-level cleaner (E074, 2026-12-23)

- **Choosing with CheckM2 inflates CheckM2.** Re-selecting candidates or removing contigs by
  CheckM2's score raised its NC on Oral real (+6, +8) while true NC fell (−4, −12). CheckM2 barely
  notices contigs without its genes, so it cannot tell where a bin becomes clean: even with a
  perfect ordering it stops at 73–75 NC where exact removal gives 93. Quality estimators judge
  bins; they do not decide contig-level edits.
- **The encoder's leftover contamination looks like its host.** It is real (truth purity 0.85 in
  CheckM2's > 90% / 5–10% bins), but supervised models with truth labels separate it only at AUC
  0.75 (gradient boosting) and 0.79 (a set network over each bin's contigs). More modelling of the
  same evidence will not remove it; a new kind of evidence might.
- **Synthetic contamination must reproduce the real confusion.** Contigs injected from
  neighbouring clusters are separated at AUC 0.997 through depth, which real contaminants share
  with their host; on real bins the same model reaches 0.77.
- **Species labels track truth for what a refinement removes** (Oral real: 62% own species
  against truth's 56% own genome), so on the cohort they give a check independent of CheckM2.
- **`checkm2-counts`:** CheckM2's features are sums over a bin's proteins, so per-contig counts
  (genes and DIAMOND once per dataset) reproduce it (98% NC agreement) and score any contig set in
  milliseconds.

## New evidence for look-alike contigs (E075, 2026-12-24)

- **MEGAHIT's assembly graph is cheap to rebuild and weak as evidence.** Its joins are 141-base
  end overlaps of the final contigs (identical to `contig2fastg 141`), so no extra assembler
  output is needed. But only 12–23% of contigs of at least 1 kb have a join, and joins cross
  genomes about half the time on real assemblies: GraphBin-style propagation added DNA at
  38–45% precision (Oral real, truth) and 47–58% own genus (cohort), and removing contigs whose
  neighbours sit in other bins removed mostly the bin's own DNA (91% own genus). Repeats and
  strains break MEGAHIT contigs at exactly the places the graph would need to be informative.
- **Check the label ceiling before porting a taxonomy-trained model.** Metabuli's genus and
  species labels lifted the supervised separation of the leftover contamination only from 0.746
  to 0.784, and CAMI's true labels separate contigs of a known other genome only at 0.84–0.88, so
  GenomeFace's composition model (trained to separate genera) could not do better; the check cost
  minutes, against extracting a 2.8 GB CUDA package with no public code.
- **A missing label can leak the truth into a label oracle.** Giving true labels only to contigs
  the truth knows made "no label" mark exactly the unknown contigs (AUC 0.915, 80 NC, against a
  fair 0.842 and 77). Keep the real classifier's pattern of missing labels in such oracles.
- **The leftover contamination in real near-miss bins is chimeric and same-genus DNA.** In the
  default's near-miss bins on Oral real, chimeric contigs are 51% of the extra DNA, other known
  genomes 37% and contigs shared by strains 8%; dropping every chimeric contig (an oracle) adds
  only 3 NC; on the cohort, other-genus contigs
  are already separable (AUC 0.889 against genus labels) and new evidence adds 0.004–0.019.
- **Amino-acid usage and protein-hit identity add nothing to TNF, depth and gene content.**
- **Selection has no room by truth.** Of 21 distinct pool candidates CheckM2 rates NC that the
  default's selection leaves out on Oral real, none is a true NC genome the bins lack.
- **Pre-registered conditions on the expensive arms kept E075 free.** GenomeFace and a mapping job
  for paired-end links were each tied to a cheap result first; neither condition held.

## Completion on real data, and short contigs (E076, 2026-12-24)

- **The cohort's room is completion, and its missing DNA is short.** Giving the default's
  incomplete cohort bins every unbinned contig of their own Metabuli species takes
  `checkm2-counts` NC from 319 to 343; 52% of that DNA is in 1-2.5 kb contigs, whose
  neighbourhoods in the encoder's space are the poorest (same-species kNN share 0.55 at 1-1.5 kb
  against 0.88 at >= 10 kb). Oral real has almost no such room (+3 real genomes).
- **Post-hoc recruiters cannot be made strain-safe without labels.** Trained on species labels
  the recruiter's ceiling is +10 to +15 NC on the cohort, but on Oral real, where sister strains
  share a sample, every truth-free version added the wrong strain (bp precision 0.32-0.52 by
  truth): labels from homology to the cohort's own NC bins are species-level (81% agree with
  Metabuli's species, 55% with truth on Oral real), and labels from a bin's hidden periphery do
  not describe the contigs left outside it (E068's lesson again). A redundancy veto (the contig
  must not align to the bin's own contigs) and an own-sample depth gate barely help: CAMI II's
  sister strains differ in sequence, not in abundance or overlap.
- **The taxonomy mode can recruit with its own labels:** nearest bin plus the same Metabuli
  species gives the cohort +14 NC (+8 held out, Q +15.4) with Oral real 76 NC at purity
  0.8396 (default 0.8447): a near miss of E076's Mac gate, kept as an option.
- **Fix the representation where the losses are, not after it.** Extra 1-2.5 kb fragment
  views in the encoder's training (depth re-sampled at the fragment's length) raised the
  1-2.5 kb same-species share by 0.04-0.06 in all three probe samples and the probe's NC from
  127 to 132 (MQ +8, Q +3.7; Mac, one member), at no extra run time. A gain in clustering keeps
  strains apart where a recruiter mixes them.
- **Reference labels make recruitment strain-safe enough; the VM confirmed it.** T-rec (the
  taxonomy mode's own species labels, nearest bin, marker and sequence vetoes, and a
  neighbourhood majority) gave the cohort +12 NC (334 against the mode's 322; held out +3) and
  Oral real +4 at purity −0.004, in 1.4 minutes. The neighbourhood majority was the test that
  removed the other-genome additions a label alone lets through.
- **On the encoder the genus split no longer adds NC by itself** (cohort 322 against the
  default's 323; +21 on the old default): the encoder already keeps genera apart. It still
  raises MQ, Q and Oral real's purity, and it is what T-rec builds on.
- **A test that allows zero events never tests the code after them.** The end-to-end test
  accepted a run with no recruits, so the first VM job crashed in the statistics after the
  stage (the pooled pass's length map lacked the recruits). Force the event in a test,
  monkeypatching if needed, whenever a stage changes the binning.
- **Check `git add -A` against large files before committing a scratch-heavy experiment
  folder,** and never `filter-branch` with untracked copies you need: the rewrite checks out
  the new tree and deletes the files it dropped.

