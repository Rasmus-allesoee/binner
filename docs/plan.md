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
later decision is anchored. Steps 1–3 are done. Steps 4–6 run in order:
about 75–140 hours on 8 vCPUs, or about 1–2 days on 32 vCPUs, unattended and
well within the credits' six weeks.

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
4. **Cloud runner.** Add `scripts/gcp.sh run`: start the VM, pull this repo
   from GitHub, mask the apt timers for the boot, run one command with a log,
   stop the VM when the command ends or fails, and enforce a hard maximum
   runtime. Test it on a tiny job first.
   - *Options:* a machine type (up to 32 vCPUs; cloud.md) and a data disk per
     job.
   - *Pilot:* time strobealign `--aemb` against SAM output, scaling from 8 to
     32 threads, and parallel CAMI downloads. Step 5 picks its machine from
     these numbers.
5. **Data preparation** (about 35–60 VM-hours; benchmarks.md has the
   estimate). Add `binbench prepare` for the CAMI II toy human sites.
   - *Inputs:* per-sample reads, gold-standard assemblies and mappings,
     downloaded with checksums. Each download runs while the previous sample
     maps.
   - *Depth:* strobealign `--aemb` for depth. BAMs only for COMEBin on
     multi-split Oral.
   - *Multi-split datasets:* concatenate each site's per-sample assemblies
     with sample prefixes, and map every sample to the concatenation.
   - *MAM datasets:* for the first sample of each dev site, map all of the
     site's samples to that sample's assembly.
   - *Harness change first, with tests.* Multi-split truth gets per-sample
     genome ids (`S6|OTU_97.x`). NC counts distinct genomes, and genome–sample
     pairs are reported too. `binbench` scores both universes (all contigs and
     ≥ 2 kb) in every run.
   - *Order:* the Oral MAM target first, so the dev loop has data within
     about a day. Then multi-split Oral (harness validation), then
     Gastrointestinal and Skin, then the test sites (Airways, Urogenital),
     which stay sealed.
   - *Bookkeeping:* process one site at a time and delete its reads after
     mapping. Record checksums and sizes in the cards. Archive the prepared
     inputs (not reads or BAMs) to the bucket.
6. **Baselines in tiers** (about 40–80 VM-hours; benchmarks.md says why
   several).
   - *Tier 1:* SemiBin2, VAMB, MetaBAT2 and our floor, on every dev site and
     MAM target.
   - *Tier 2, multi-split Oral only:* COMEBin, and TaxVAMB if its taxonomy
     step fits.
   - *Tier 3, optional:* a CompleteBin CPU pilot of at most about 8 VM-hours;
     QuickBin if time remains.
   - *Validation rule (benchmarks.md):* on multi-split Oral at ≥ 2 kb, our
     SemiBin2, COMEBin and VAMB are each within ±15% of TaxVAMB's 178, 206
     and 198, and MetaBAT2 is the lowest of the four.
   - *Then:* one milestone run of tier 1 on the test sites fixes the reference
     numbers.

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
