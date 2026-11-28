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

## M1: Where do we stand?

Goal: trustworthy standard-metric numbers for the field and for us, so every
later decision is anchored. Its steps run in order, except that 3 and 4 are
independent of each other.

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
3. **Protocol, published numbers and the tool audit.** Read the VAMB,
   SemiBin2, COMEBin, TaxVAMB and GenomeFace benchmark sections and their
   code.
   - Fix the protocol details marked *verify* in [benchmarks.md](benchmarks.md),
     and fill its published-numbers table with exact sources.
   - Decide the dev-loop protocol. The owner's MAM (bin one sample's
     assembly, with every sample's reads mapped to it) is cheaper for fast
     iteration than the concatenated multi-split assembly; keep multi-split
     for headline comparisons.
   - Audit the newer binners for ideas and baseline candidates: CompleteBin,
     SCGBinner, DCVBin, QuickBin, LorBin, MetaCAT, REMAG, and any released in
     2026. Many are in the owner's `agent_context/` (local, not in Git). Add a
     baseline only if it is runnable on CPU and reports strong CAMI II results.
     E045 made candidate generation M2's lever, so record how each tool builds,
     splits and refines its candidate bins.
4. **Cloud runner.** Add `scripts/gcp.sh run`: start the VM, pull this repo
   from GitHub, mask the apt timers for the boot, run one command with a log,
   stop the VM when the command ends or fails, and enforce a hard maximum
   runtime. Test it on a tiny job first.
5. **Data preparation.** Add `binbench prepare` for the CAMI II toy human sites:
   download with checksums, concatenate per-sample gold-standard assemblies
   with sample prefixes, build truth, and map every sample's reads for depth.
   - Prepare the dev sites (Oral, then Gastrointestinal and Skin).
   - Prepare the test sites too (Airways, Urogenital), but leave them sealed.
   - Record checksums and sizes in the cards.
   - Archive the prepared inputs (not the reads) to the bucket.
6. **Baselines.** Run SemiBin2, MetaBAT2, VAMB and COMEBin (if it is feasible
   on CPU) and our floor on the dev sites, each in its own pixi environment.
   Check that SemiBin2 and VAMB land near their published numbers, which
   validates the harness. Then do one milestone run of the same baselines on
   the test sites to fix the reference numbers.

**Done when:** `binbench table` shows all baselines on every prepared dev site,
the published-number table is filled in, and E044 and E045 have verdicts
(both done).

## M2: our first real binner in this repo (rough)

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

**Where the old code lives**, under `../dl_binner/src/dl_binner/`:
- `multiview/` and `bootstrap/`: the learner;
- `density/`: E023 grouping;
- `selection/` and `candidate/`: E032 selection;
- `io.py` and `runner.py`: old I/O.

Do not bring back without new evidence: the GLM hybrid (`hybrid/`), context
tokens (`context/`), taxonomy (`taxonomy/`), the competitive scorer
(`competitive/`) and the genome graph (`genomegraph/`).

## M3 and later (direction, not plan)

- Iterate on the dev suite toward and past SemiBin2/COMEBin, with milestone runs
  on the sealed test suite at each major version.
- Ideas with published support to test:
  - representation trained on many reference genomes (GenomeFace) or with
    taxonomy (TaxVAMB);
  - selection signals for DNA without markers (composition and depth
    consistency, bp-aware tie-breaks), if the misses E045 found grow on our
    own candidates;
  - assembly-graph or read-link information;
  - long reads (CAMI III has them).
- A real-data check with CheckM2, and resource measurements.
- Product polish: GPU option, Conda packaging, documentation.
