# Plan

A living roadmap of milestones. Plan the next milestone in detail and later ones
loosely, and rewrite this file when evidence changes direction (record the
reason in [decisions.md](decisions.md)). The current step and its prompt live in
`STATE.md`.

**Deadline:** the Google Cloud Free Trial credits expire on 2027-01-12. The
balance is shown in the Cloud console only. Heavy cloud work such as data preparation and
baseline runs should happen before then. After that, any spending needs the
owner's decision.

## M0: Foundation (done 2026-11-27)

What was built:
- a clean repository and agent rules;
- the harness: truth, AMBER-style metrics, dataset registry, run log and
  sealed-test guard;
- a floor baseline binner;
- tests and CI;
- a distillation of dl_binner's lessons.

## M1: Where do we stand? (done 2026-12-02)

Goal: trustworthy standard-metric numbers for the field and for us, so every
later decision is anchored. Done with two changes (D026, D027): COMEBin is
deferred and its published number stands, and tier 1 on the test sites moves
to M2's first milestone run.

1. **E044 (done 2026-11-27): our old best versus SemiBin2 on the standard
   metric** ([note](../experiments/E044-oral-standard-metric/README.md)).
   - On the pooled Oral GSA, E040 recovers 222 NC genomes against SemiBin2's
     150.
   - The lead is entirely genomes a single contig can recover: 162 of 162
     against 77.
   - SemiBin2 recovers more fragmented genomes: 73 against 60, and 107 against
     77 on contigs ≥ 2.5 kb.
   - dl_binner's weak part is grouping (it over-splits and leaves DNA
     unassigned). Its learner adds nothing over raw features on contigs
     ≥ 2.5 kb.
   - SemiBin2's weak part is purity.
   - The union of the two is 253 NC.
   - Verdict: no wholesale port; M2 below is rewritten accordingly.
2. **E045 (done 2026-11-28): can a truth-free selector harvest the
   complementarity?** Yes ([note](../experiments/E045-marker-selection/README.md)).
   - DAS Tool's selection over E032, SemiBin2 and SemiBin2 pre-reclustering
     bins, scored with SemiBin2's 107 markers, recovers 252 NC genomes. That
     includes 92 fragmented genomes, against a union of 253 (91).
   - Binette's reaches 251.
   - The marker score separates NC bins with AUC 0.985.
   - Selection is not the bottleneck; the candidate pool is (D022).
3. **Protocol, published numbers and the tool audit (done 2026-11-28, D023).**
   [benchmarks.md](benchmarks.md) now holds the settled protocol with
   sources, the published numbers and the audit.
   - *Headline:* multi-split on per-sample gold-standard assemblies of the five
     CAMI II toy human sites. Each sample is scored against its own truth, and
     NC counts distinct genomes.
   - *Two scored universes for every run:* all contigs (headline) and contigs
     ≥ 2 kb (the VAMB/TaxVAMB convention).
   - *Dev loop:* MAM on the first sample of Oral, Gastrointestinal and Skin.
   - *Published numbers:* mostly in figures. TaxVAMB's Fig. 2 has printed
     values for Oral and Urogenital, which become the harness validation
     target.
   - *Audit:* candidate generation in strong tools means many clusterings plus
     selection, marker cannot-links, marker-guided splits, fusion of partial
     bins and late short-contig recruitment.
4. **Cloud runner (done 2026-11-28).** `scripts/gcp.sh run` runs one command
   unattended at a pushed commit ([cloud.md](cloud.md)).
   - *What it does:* sets the machine type (up to 32 vCPUs) and a job disk,
     holds OS updates, logs to the bucket, and stops the VM on success,
     failure or the time limit. All three paths were tested.
   - *Pilot (benchmarks.md):* mapping takes about 1–3 minutes per sample on
     32 vCPUs. CAMI's download speed (11–14 MB/s) is now the bottleneck.
5. **Data preparation (done 2026-11-29).** Add `binbench prepare` for the CAMI II toy human sites.
   - *Result:* all eight datasets are ready, with cards and archived inputs:
     five multi-split sites (Oral with BAMs) and three MAM targets, which are
     also on the Mac. It took about 9 VM-hours and about $9 (benchmarks.md).
     Perfect bins give each dev dataset's ceiling (benchmarks.md).
   - *Changes from the plan below:* several downloads at once did not beat
     CAMI's per-client cap; the four sites without BAMs ran on n2-standard-16;
     Oral's BAMs stay in the bucket while COMEBin may still run (D027).
   - *Inputs:* per-sample reads, gold-standard assemblies and mappings.
     - Each read file comes as its 1 GiB Swift segments, each checked against
       its MD5; the server refuses byte ranges on the whole object.
     - Each download runs while the previous sample maps. Try 2–3 samples at
       once to see whether the server gives more than 14 MB/s.
   - *Depth:* strobealign `--aemb` for depth. BAMs only for COMEBin on
     multi-split Oral.
   - *Multi-split datasets:* concatenate each site's per-sample assemblies
     with sample prefixes, and map every sample to the concatenation.
   - *MAM datasets:* for the first sample of each dev site, map all of the
     site's samples to that sample's assembly.
   - *Harness change first, with tests (done 2026-11-28).* Multi-split
     genomes are scored per sample (`S6|OTU_97.x`). NC counts distinct
     genomes, and genome–sample pairs are reported too. `binbench` scores both
     universes (all contigs and ≥ 2 kb) in every run.
   - *Order:* the Oral MAM target first, so the dev loop has data within
     about a day. Then multi-split Oral (harness validation), then
     Gastrointestinal and Skin, then the test sites (Airways, Urogenital),
     which stay sealed.
   - *Bookkeeping:* process one site at a time and delete its reads after
     mapping (since E047 the reads are mirrored in the bucket instead, D025).
     Record checksums and sizes in the cards. Archive the prepared inputs
     (not BAMs) to the bucket.
6. **Baselines in tiers** (done 2026-12-02; benchmarks.md says why several
   and what they cost).
   - *E046 (done 2026-11-29, D024):* the harness passes on multi-split Oral
     for SemiBin2 (172 against 178 at ≥ 2 kb), VAMB (181 against 198) and
     MetaBAT2 (lowest). COMEBin waits for a free T4.
   - *E047 (done 2026-11-30):* tier 1 on every dev dataset. SemiBin2 from
     split-contig depth is within 5% of its BAM run on Oral and leads on all
     contigs everywhere: multi-split Oral 156, Gastrointestinal 153, Skin 142;
     MAM targets 52, 21, 14 (benchmarks.md). The test sites' split-contig
     depth is prepared, not scored.
   - *E048 (done 2026-12-02, D027):* COMEBin deferred. The GPU set-up works,
     but the Spot T4 was preempted 30 seconds into COMEBin and no on-demand T4
     was free for 3 hours. Its published 206 at ≥ 2 kb stands.
   - *D026:* COMEBin on the MAM targets, TaxVAMB and tier 3 are not run; tier
     1 on the test sites runs with our binner at M2's first milestone.
   - *Tier 1:* SemiBin2, VAMB, MetaBAT2 and our floor, on every dev site and
     MAM target.
   - *Tier 2 (D025):* COMEBin on multi-split Oral with contigs ≥ 2 kb
     (TaxVAMB's pre-filter) and on the three MAM targets at its default;
     TaxVAMB if its taxonomy step fits.
   - *Tier 3, optional:* a CompleteBin CPU pilot of at most about 8 VM-hours,
     at its published settings (a run changed to fit is labelled as modified
     and kept out of headline comparisons); QuickBin if time remains.
   - *Validation rule (benchmarks.md):* on multi-split Oral at ≥ 2 kb, our
     SemiBin2, COMEBin and VAMB are each within ±15% of TaxVAMB's 178, 206
     and 198, and MetaBAT2 is the lowest of the four.
   - *Then:* one milestone run of tier 1 on the test sites fixes the reference
     numbers.

**Done when:** `binbench table` shows all baselines on every prepared dev site,
the published-number table is filled in, and E044 and E045 have verdicts.
Met on 2026-12-02 for tier 1 (E047), with COMEBin's number taken as published
(D027).

## M2: our first real binner in this repo (done 2026-12-04, D031)

E044 sets the shape of M2. Build these core stages in `src/binner`:
- **Representation.** Start with z-scored tetranucleotide frequencies and log
  depth. A learned representation (contrastive, multi-view; dl_binner's
  E016/E031 learner and the SemiBin2/COMEBin ideas) enters only if it beats
  that on E044's kNN diagnostic by ≥ 0.05 on contigs ≥ 2.5 kb. The old
  learner did not.
- **High-recall grouping** that joins a genome's fragments: graph or density
  clustering at several resolutions. This was dl_binner's weak part.
- **Marker-guided splitting** of merged clusters, as SemiBin2's reclustering
  does. That step took SemiBin2 from 46 to 73 fragmented NC genomes.
- **Ideas from the audit** ([benchmarks.md](benchmarks.md)):
  - many clusterings at several resolutions feeding the selector (CompleteBin,
    COMEBin, LorBin);
  - marker cannot-links during clustering;
  - fusion of partial bins (QuickBin), which targets E044's over-splitting;
  - late recruitment of short contigs, which the all-contigs universe
    rewards.
- **Candidate pool and selection.** Intact long contigs are candidate bins
  (dl_binner's strength: 162 of 162 single-contig genomes).
  - DAS Tool's trim-and-rescore selection, with SemiBin2's 107-family markers,
    runs over the whole pool (D022). In E045 it harvested 252 of a 253-genome
    union.
  - Since selection takes nearly every NC bin the pool offers, M2's effort
    goes into candidate generation.
  - Measure each candidate generator by its truth-assisted ceiling
    (E045's `ceiling.py`) and by what the selector then recovers.

Rebuild cleanly rather than copying the old code. Gate: clearly above the floor,
and approaching SemiBin2 on dev NC; on fragmented genomes, at least SemiBin2's
count.

**How M2 runs (D026).**
- Iterate on the three MAM targets on the Mac: 39,000–106,000 contigs each.
  The references there are SemiBin2's 52, 21 and 14 NC on all contigs, and
  the floor's 12, 1 and 0.
- Use the VM only to check a winner on the multi-split dev sites, with Spot
  VMs.
- *E049 (done 2026-12-03, D028):* the v0 pipeline in `src/binner`.
  - What it is: marker genes, a candidate pool of intact long contigs plus 96
    Leiden runs over TNF and weighted depth, and DAS Tool selection.
  - Result: 97 NC on all contigs (55, 21, 21) against SemiBin2's 87, and now
    `configs/default.yaml`.
  - Selection takes 97 of the pool's 105-genome ceiling, so the pool is the
    limit.
  - On fragment-required genomes v0 trails SemiBin2 (49 against 53); the gate
    is not met yet.
- *E050 (done 2026-12-03, D029):* grew the pool where E049's loss table
  pointed.
  - Kept: groups of long contigs along the kNN graph with marker
    cannot-links, and DAS Tool's size tie-break. Result: 113 NC (57, 28,
    28), and fragment-required 65 against SemiBin2's 53. The fragment gate
    is met on the MAM targets.
  - Dropped: node-size grids and marker-guided splitting.
  - The pool still misses short-contig genomes (31), composition twins (27)
    and contaminated genomes (13).
- *E051 (done 2026-12-03, D030):* v0's multi-split mode and its check on
  the multi-split dev sites, one Spot VM job (about $4).
  - Split-and-cluster (features over all samples, graph, Leiden grid and
    selection per sample) became the default; cluster-and-split stayed an
    option until E053 deleted it.
  - Result: 543 NC on all contigs (Oral 196, Gastrointestinal 161, Skin
    186) against SemiBin2's 451, and 611 against 491 at ≥ 2 kb.
    Fragment-required 367 against 323. **M2's gate is met** on every dev
    dataset.
  - The diagnostics name M3's first targets: a combined SC + CS pool, marker
    cannot-links that tolerate a few duplicated families, composition twins
    and short contigs.
- *E052 (done 2026-12-04, D031):* M2's first milestone run, the sealed
  test sites Airways and Urogenital opened once for v0 and tier 1 (one
  Spot VM job, about $3.3).
  - **The lead holds:** 250 NC on all contigs (125, 125) against
    SemiBin2's 216 (116%; dev 120%), 299 against 228 at ≥ 2 kb, and
    fragment-required 147 against 136. Every sanity check passed.
  - Grouping is level there: NC from multi-contig bins is 156 against 154.
    The lead comes from long-contig genomes and purity.
  - v0 is ahead of every published tool without taxonomy, but TaxVAMB's
    published 238 on Airways at ≥ 2 kb is well above v0's 163.
  - These numbers are the test sites' references for later milestones.

**Where the old code lives**, under `../dl_binner/src/dl_binner/`:
- `multiview/` and `bootstrap/`: the learner;
- `density/`: E023 grouping;
- `selection/` and `candidate/`: E032 selection;
- `io.py` and `runner.py`: old I/O.

Do not bring back without new evidence: the GLM hybrid (`hybrid/`), context
tokens (`context/`), taxonomy (`taxonomy/`), the competitive scorer
(`competitive/`) and the genome graph (`genomegraph/`).

## M3: past the best published numbers (opened 2026-12-04)

Goal: grow v0's candidate pool and representation where E051's dev
diagnostics lose genomes, and learn whether taxonomy is needed to reach
TaxVAMB's published numbers. Everything is decided on dev data and
published numbers; the test sites stay sealed until M3's milestone run.

**Where v0 stands.**
- *Dev:* 543 NC on all contigs on the multi-split sites at M3's start, 564
  after E053. Selection takes 95% of the pool's 570-genome ceiling (E051),
  so the pool is the limit.
- *Reachable genomes no candidate recovers (E051):* 119 short-contig, 113
  contaminated, 99 composition twins (58 on Oral), 39 long-contig.
- *Against TaxVAMB 2026 at ≥ 2 kb (published; our evaluator gives the same
  tool 90–99% of its count):* level on Oral, Gastrointestinal and
  Urogenital by ratio to SemiBin2; behind on Skin (247 against v0's 212)
  and Airways (238 against 163).

**Targets, in E051's order, each measured offline on the logged dev pools
first:**
1. **A combined SC + CS pool.** *Dropped (E053, D032).* On top of the
   tolerant groups CS adds 3–4 genomes, not the 14 it added to the strict
   pool, and on Oral it costs 102 minutes against SC's 30.
   Cluster-and-split is deleted from `src/binner`.
2. **Marker cannot-links that tolerate a few duplicated families.** *Done
   (E053, D032):* groups tolerating 4 duplicated families, added beside
   the strict ones, gain 21 NC (564 against 543), confirmed end to end by
   the VM job at no runtime cost; they are the default. Still open: 42
   long-contig pairs, half not kNN neighbours, half lost to single
   linkage's join order.
3. **Composition twins and short contigs: a better representation.** E054:
   160 of the 167 missed twin pairs are same-species strains whose depth
   profiles are nearly identical (likely cross-mapping), so a strain-aware
   depth is the first lever for twins; taxonomy cannot reach them.
   - *Strain-aware depth (E057, D036): drop EM over the concatenation;
     depth stays the lever.* The oracle depth gains +41 NC (71 twin pairs).
     EM over the ten-assembly concatenation scatters genomes (−20 NC beside,
     −85 replacing), because most reads tie between copies of one sequence
     in different assemblies. EM within each assembly separates 10 of
     GI's 19 twin pairs (card 1, oracle 17), but in v0 on GI it gives +1
     NC (oracle +14).
   - *Per-assembly EM depth (E058, D037): keep beside the card's depth.*
     +16 NC (564 → 580; GI +7, Oral +5, Skin +4); replacing the card's
     depth gives −2. Most of the gain is the ratio of the two depths (in how
     many assemblies a sequence occurs). It is M3's working depth on the
     multi-split dev sites (`files.depth_card_asm_em`). It enters the
     headline only through a truth-free depth step in `src/binner` that
     uses stock strobealign (SAM with secondary alignments). Still open
     toward the oracle (+41): ties by alignment score (which that step gives
     anyway), bin-informed EM, a non-redundant pan-assembly.
   - *A learned representation (E059, D038): drop for now.* 70–86% of raw
     features' wrong neighbours are another strain of the same species,
     including in the short-, mid- and long-contig loss classes. Supervised
     metric learning on held-out species (six models), and even labels on
     every genome's long contigs, do not beat raw features, so the
     self-supervised encoder did not run. The lever for twins and for most
     "short-contig" losses is strain-aware depth: the depth step comes next
     (E060). Measured headroom for later: recruiting unbinned contigs into
     their genome's bin would add up to +69 NC (≥ 1 kb) or +100 (≥ 500
     bp). Recruiting to the nearest bin centre fails on strains (9–42%
     precision), so recruitment, and a learned recruiter, follow the depth
     step.
   - *The depth step (E060, D039): keep; Skin confirmed it.*
     `binner depth` streams stock strobealign's SAM with secondary
     alignments and keeps each pair's placements tied at the best alignment
     score. Its 1/n and per-assembly EM columns (`sam`) give Oral 225 NC
     against 207 and Gastrointestinal 175 against 175 (H3₂ +18). Where
     strains differ (Oral), strain neighbours fall by 9% and the other
     wrong neighbours by 20%; Gastrointestinal's near-identical twins do not
     move. It is the product's depth step. It maps 3–8× slower than
     `--aemb`. Skin gives 203 against 198, so `sam` is the working depth
     on all three dev sites: 603 NC against 580 (`files.depth_sam`).
     Upstream depth work stops here for now.
   Candidates, cheapest first:
   - recruitment of short contigs into finished bins (QuickBin's residue,
     CompleteBin's 900 bp floor), which the all-contigs universe rewards
     (*E062, D041: keep, target 6*);
   - read-pair links between contigs, from the mirrored reads (QuickBin,
     METAMVGL, Binnacle). *Measured on CAMI (E061): absent.* Only
     0.01–0.04% of pairs link two contigs, mostly across genomes, because
     gold-standard contigs end where read coverage ends. Revisit on real
     assemblies;
   - a learned or pretrained representation (GenomeFace, COMEBin,
     SemiBin2), held to M2's rule: it must beat raw features on E044's kNN
     diagnostic. This includes genome language models and CompleteBin's
     transformer over TNF patches: the owner raised them as an upgrade for
     any part of binning, not only twins. In the owner's thesis, CompleteBin
     was best at recovering short contigs. *Measured in E059 (D038): no
     learned metric of these inputs beats raw features; pretrained
     reference models would be reference-assisted on CAMI II.*
4. **The taxonomy question.** *Headroom measured (E054, D033): keep.*
   - Perfect species labels on contigs ≥ 2 kb would add 63 NC (genus 26,
     species on every contig 116). Most of it is on Skin, and it comes from
     contaminated candidates, not twins.
   - A genome's own NCBI taxid (RefSeq overlap) would give +245: keep that
     leak out of any headline.
   - *Real classifier on Skin (E055, D034): keep.* Metabuli 1.2.0 with GTDB
     R226 species representatives; one extra candidate per species and
     sample gives 232 NC against 194 (+38; 267 against 220 at ≥ 2 kb),
     about half the oracle's gain for that use. Cannot-links, splits and
     kNN propagation lose to it with real labels. The mode is in
     `src/binner` (`taxonomy_candidates`, off by default) and reported apart
     from the headline.
   - *On every dev site (E056, D035): keep.* On Gastrointestinal and Oral,
     whose labels were never inspected, the unchanged mode gains +13 and +9
     NC (oracle +21 and +16). The three sites give 624 NC on all contigs
     against the reference-free 564, and 702 against 631 at ≥ 2 kb. The
     mode is v0's reference-assisted configuration, and it runs on the test
     sites at M3's milestone, beside the headline.
   - Open: genus candidates beside species ones, the only exploratory
     extra that gains on all three sites (+12 NC), need their own
     experiment before `src`. Crossing labels with the graph's clusters
     adds nothing.

5. **Recover the genomes the pool already holds: selection and candidate
   surgery (E061, D040: change).** Under the working depth (580 NC), 375 reachable
   genomes are missed: short-contig 124, contaminated 110, twin 80, "in
   pool, not selected" 33, mid-contig 17, long-contig 11. SemiBin2, VAMB
   and MetaBAT2 recover none of the short-contig losses and one twin
   between them; what they recover lies in "in pool, not selected" (10–17
   each) and "contaminated" (4–10 each). SemiBin2 recovers 37 of the 375
   (`experiments/E060-alignment-score-depth/next-targets.json`). So 143
   genomes are already more than 90% together in some candidate, and v0
   loses them after clustering. That revisits D022's premise that the pool,
   not the selection, is the limit. Candidates:
   - selection: a score aimed at the NC thresholds, a CheckM2-based
     estimate (as Binette uses), and a global choice (an integer program
     or beam search) against DAS Tool's greedy pick;
   - candidate surgery, added beside the pool: SemiBin2's marker-seeded
     k-means split (worth 44–80 NC per site to SemiBin2 itself),
     marker-driven recursive Leiden (adaptive resolution per candidate,
     E023's idea rebuilt), QuickBin-style leave-one-out purification, and
     CompleteBin's rule that drops short contigs carrying redundant
     markers.
   Each is measured offline on the logged pools first (E050: replaying
   selection on a run's pool reproduces its bins).
   - *Measured (E061, D040): change.* The best truth-free variant, SemiBin2's
     split in TNF plus S4 (exact marker ties go to the version that fits
     v0's kNN graph better), gains +7 NC over the three sites (603 → 610),
     with purity up on every site. S4 alone gives +5 and gains on every
     site. It stays a candidate to bundle with a later change to bins.
     Ranking marker-estimated NC candidates first (greedy or by integer
     program) loses on Skin. Recursive Leiden adds nothing, and marker-only
     purification collapses purity. Perfect selection would add +29 and
     truth-cleaned candidates +91. But true-label oracles show v0's
     features separate only a quarter (Oral) to a tenth (Skin) of the
     contaminated mixtures, so the pool is limited by the features.
6. **Complete bins with short contigs: recruitment (E062, D041: keep).**
   Under the `sam` depth, v0 misses 352 reachable genomes: short-contig 137,
   contaminated 93, twin 62, "in pool, not selected" 34, mid-contig 18,
   long-contig 8. E059's nearest-centre recruiter failed on strains (9–42%
   precision).
   - *Measured (E062, D041): keep.* Perfect recruitment would add +108 NC
     under `sam` (603 → 711): +37 from 500–999 bp contigs, +74 from
     unbinned eligible ones.
   - Three things gain together: E061's S4 tie-break; fusion, where a
     non-selected candidate that is a split-off piece of a bin's genome joins
     it; and a likelihood recruiter from 500 bp. Each selected bin is a
     genome model (negative-binomial reads per depth column and 4-mer
     composition) with background components as "none of these".
     Leave-one-bin-out calibration sets the rejection.
   - Together they give +29 (632; 690 at ≥ 2 kb), with purity down at most
     0.005 on every site, confirmed end to end. It is the default.
   - The learned recruiter (a classifier of v0's own bins with fragment
     views) beats the likelihood recruiter by 9 NC offline (+1, +3, +5) but
     costs purity, and it needs PyTorch (E063 resolved both: target 7).
   - Fusion merges markerless strain components on Skin (fixed in E063).
7. **The learned recruiter in the product, strain-aware fusion (E063, D042,
   D043: keep).**
   - *Diagnosed first:* fusion refused 14–25 Mb of genuine genome pieces
     per design site over one shared marker family, and merged strains whose
     per-assembly EM depth differs. The calibration's false accepts were
     half distant genomes, landing on bins covered in only 1–3 samples.
   - *Strain-aware fusion ("union"):* a candidate joins the bin the genome
     models prefer for ≥ 70% of its bp with the candidate removed; E062's
     pairs join only if their EM depth agrees.
   - *The learned recruiter:* a softmax regression of each sample's own
     components with fragment views, gated by the likelihood test's
     agreement and depth typicality. A linear model matched E062's network
     and was better calibrated, so it is numpy, not PyTorch (D042).
   - Together: +17 NC (649; GI 188, Oral 244, Skin 217), purity up on every
     site, the added bp 90–95% correct. It is the default.
   - Grouped calibration by depth support and designed strain outliers were
     tried and dropped.
8. **A diverse dev site: CAMI II marine (E064, D044: done).**
   - *Marine replaces Skin in the decision suite:* GI and Oral to design on,
     marine the holdout. This revises E064's Q4 rule at the owner's
     request: Skin shares 51% of its genomes with Oral by sequence. Skin
     stays a dev dataset outside the suite.
   - *The default holds there:* 163 NC against SemiBin2's 122. Every M3
     mechanism held or gained there (S4 neutral, recruitment +8, union
     fusion +1, learned recruiter +9).
   - *The loss diagnosis on all four sites:* the largest class is
     fragmented genomes, which need contigs under 500 bp (1,096 genomes),
     then those reachable only from 500 bp (148).
   - *Infrastructure:* a C3D Spot VM, about 2.7 times cheaper per vCPU.
   - *The owner moved M3's milestone run back;* the work continues on NC
     recovery.
9. **Fragmented genomes: the virtual co-assembly (E065, D045: keep).**
   - *Diagnosed first:* a genome that needs contigs under 500 bp was never
     90% sequenced in any one sample (0 of 552 on the human sites, 9 of
     marine's 544). It is a target only because AMBER sizes genomes by their
     assembled bp. With perfect labels on every neighbour, such contigs would
     add 22 NC on GI and Oral, 5 of them real.
   - *The missing evidence is in the other samples.* Contigs of all samples
     are merged into pieces along unambiguous exact overlaps, and v0 runs
     once more on the pieces. Each sample keeps the better version of a
     genome by marker quality.
   - *Result:* 742 NC on the suite against 595 (GI 190, Oral 253, marine 299
     against 163), purity within 0.0044 or better, no genome lost. It is the
     default.
   - *Measured and dropped:* v0's graph from 500 bp (+3 on GI, −5 on Oral, at
     three to four times the graph time).
10. **The virtual co-assembly on real assemblies (E066, D046: keep).**
    - *Why:* gold-standard contigs have no errors, and in simulation one wrong
      base per 10 kb cut linked pieces from 316 kb to 8 kb.
    - *Diagnosed first:* MEGAHIT per sample on Oral's and marine's reads gives
      contigs with about 1% errors at low coverage (CAMI II's reads carry 3.2%).
      Two contigs of one genome from two samples differ at about 2%,
      independently. Exact linking reaches almost nothing; an oracle that
      trusts every same-genome overlap would make 143 and 153 genomes reachable
      against 99 and 77 without linking.
    - *Result:* a calibrated error-tolerant linker (ε = 8 × the run's 10th
      percentile of cross-sample containment divergence) gives Oral's real
      assembly 73 NC against 60 and marine's 88 against 55, none lost, purity
      equal or up. The gold-standard suite stays at 742 (ε is 0 there).
      SemiBin2 gets 41 on Oral's real assembly. It is the default.
    - *Real-assembly sites join the decision suite* as a second tier
      (`cami2-oral-megahit` to design on, `cami2-marine-megahit` the holdout).

11. **Where real assemblies lose genomes (E067, D047: done).** On Oral's real assembly the
    default keeps 66 of 117 real genomes. The losses are bins mixed with other genomes and
    incomplete; chimeras, selection, graph propagation and a self-supervised encoder are
    measured and dropped. The next upgrade is chosen from the measured headroom.
12. **A learned linker (E068, D048: drop).** A classifier fitted on true labels separates one
    genome from two far better than divergence (AUC 0.85 against 0.74, from depth across
    samples), but its links make no more genomes reachable with clean pieces (117 against
    116; perfect decisions 147): pieces need about 99% right links, and the wrong
    candidates are strains. Truth-free labels from v0's bins were worse than divergence.
13. **Reference-assisted separation of mixed bins (E069, D049: keep as an opt-in mode).**
    With Metabuli + GTDB R226 labels, splitting each finished bin by genus gives Oral's real
    assembly 80 NC against 73 (none lost) and the gold-standard suite 751 against 742. On
    marine's real assembly (holdout) it gives 89 against 90 with MQ, Q and purity up.
    `configs/taxonomy.yaml` is the default plus the split. The default stays reference-free,
    because the reference is 378 GB. Species candidates (D034) and DNABERT-S as composition
    did not hold on real assemblies.
14. **A real cohort scored with CheckM2 (E070, D050: Q1 lost, Q2 keep).** On eight real
    human-gut samples (Han et al.'s Human gut II, our MEGAHIT assemblies) SemiBin2 gets 265
    NC against the default's 221; the taxonomy mode gets 242 and leads SemiBin2 on MQ, Q and
    species. For 68 of the 87 genomes we miss, no candidate in v0's pool is NC: real genomes
    vary in depth and GC within themselves, and v0's features cut those parts off. The real
    cohort joins the decision suite as a third tier (CheckM2).
15. **A learned representation for real data (E071, D053: keep).** Our own contrastive
    encoder (SemiBin2's training, reimplemented, embedding contigs from 1 kb) as v0's
    features gives the real cohort 312 NC against the default's 221 and SemiBin2's 265,
    with the pooled pass kept; the real-assembly tier holds (Oral 73 = 73, marine 88 against
    90, purity within 0.01). It is not yet the default: it is an experiment script.
16. **The encoder as a fast product stage (E072, D054: keep; speed not reached).** The
    encoder is in `src/binner`, split depth comes from `binner depth sample --halves`, and the
    default is v0 on the encoder with the pooled pass and a shorter Leiden grid: 309 NC on the
    real cohort, Oral real's purity held. Every cheaper training recipe lost NC; training still
    takes 98 minutes on the cohort.
17. **A stronger, faster encoder (E073, D055: keep).** Two encoders per sample trained with
    in-batch negatives (NT-Xent, as COMEBin), each with its own graph and Leiden grid, all
    clusters in one candidate pool: the real cohort gets 325 NC in 123 minutes (309 in 139),
    Oral real 75 in 55 minutes (71 in 142) with purity held. On held-out samples the recovery
    gain is small (+2 NC); the speed gain is solid. One in-batch member matches A0's encoder
    at a sixth to a twelfth of its training.
18. **A contig-level cleaner (E074, D057: drop).** CheckM2-scored selection and cleaning raise
    CheckM2's NC but not true NC (Oral real −4 and −12); the encoder's leftover contamination is
    real but looks like its host to every feature we have (supervised AUC 0.75–0.79). Kept as an
    experiment tool: `checkm2-counts`, CheckM2 from per-contig counts in seconds.
19. **New evidence for look-alike contigs (E075, D058: drop).** MEGAHIT's own graph (rebuilt
    exactly), amino-acid usage, protein-hit identity and Metabuli labels raise the supervised
    separation of Oral real's leftover contamination from 0.746 to at most 0.804; graph
    completion and cleaning lose NC on Oral real and the cohort; selection has no room by truth.
20. **A recovery upgrade chosen by its ceiling (E076, D059, D060: keep for the taxonomy
    mode).** Default-mode recruiters fail Oral real's strain guard without labels; with
    Metabuli's own species labels, T-rec takes the taxonomy mode to 334 NC on the cohort
    (default 323) and 79 on Oral real (70). Short-fragment views raise MQ and Q, not NC
    (modify).
21. **The next recovery upgrade (E077, D059).** Chosen the same way, by evidence-limited
    ceilings before building. Leading candidate: per-bin reassembly from every sample's reads
    (the assembly stage; real assemblies lose most there, E066; the cohort's missing DNA is in
    short contigs, E076), probed on near-miss bins of two cohort samples first. Alternative: a
    light reference that labels short contigs well enough to bring T-rec into the default.
22. **The M3 milestone (last, D056, D059).** Once, on the default, starting by 2027-01-06 at
    the latest: the gold-standard suite on the encoder (each card's halves' depth mapped first;
    742 is D046's reference, reported, D051), the taxonomy mode with T-rec (the cohort and
    Oral real), marine real (holdout) and the sealed test sets from a clean commit, against
    E052's references. About $10 stays reserved for it.

**How M3 runs.** As M2: the Mac and offline pools for the loop, Spot VM
jobs only to check a winner on the multi-split dev sites. A config is
promoted by AGENTS.md's rule. M3 ends with a milestone run on the test
sites at the next major version, against E052's references. The run also
classifies the test sites with Metabuli and runs the taxonomy mode there,
reported apart from the headline (D035).

## M4 and later (direction, not plan)

- A real-data check with CheckM2, and resource measurements.
- Long reads (CAMI III has them).
- Product polish: GPU option, Conda packaging, documentation.
