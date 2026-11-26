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
later decision is anchored. It has five steps, in order.

1. **E044: our old best versus SemiBin2 on the standard metric.** This is
   local and takes minutes. Score dl_binner's E032 and E040 Oral bins and the
   native SemiBin2 Oral bins (all on the same pooled Oral GSA, all retained
   locally in `../dl_binner/artifacts/`) with `binbench eval`.
   - Report NC and MQ, split into single-contig and multi-contig genomes.
   - Add the cheapest representation diagnostic: for our embedding and
     SemiBin2's, by contig length, the fraction of each contig's nearest
     neighbours from the same genome.

   This tells us whether rebuilding our old pipeline is worth it, and whether
   representation or grouping is the weak part.
2. **Protocol and published numbers.** Read the VAMB, SemiBin2, COMEBin,
   TaxVAMB and GenomeFace benchmark sections and their code. Fix the
   multi-split protocol details marked *verify* in
   [benchmarks.md](benchmarks.md), and fill its published-numbers table with
   exact sources.
3. **Cloud runner.** Add `scripts/gcp.sh run`: start the VM, pull this repo
   from GitHub, mask the apt timers for the boot, run one command with a log,
   stop the VM when the command ends or fails, and enforce a hard maximum
   runtime. Test it on a tiny job first.
4. **Data preparation.** Add `binbench prepare` for the CAMI II toy human sites:
   download with checksums, concatenate per-sample gold-standard assemblies
   with sample prefixes, build truth, and map every sample's reads for depth.
   - Prepare the dev sites (Oral, then Gastrointestinal and Skin).
   - Prepare the test sites too (Airways, Urogenital), but leave them sealed.
   - Record checksums and sizes in the cards.
   - Archive the prepared inputs (not the reads) to the bucket.
5. **Baselines.** Run SemiBin2, MetaBAT2, VAMB and COMEBin (if it is feasible
   on CPU) and our floor on the dev sites, each in its own pixi environment.
   Check that SemiBin2 and VAMB land near their published numbers, which
   validates the harness. Then do one milestone run of the same baselines on
   the test sites to fix the reference numbers.

**Done when:** `binbench table` shows all baselines on every prepared dev site,
the published-number table is filled in, and E044 has a verdict.

## M2: our first real binner in this repo (rough)

Build the core stages in `src/binner` informed by M1:
- a learned representation (contrastive, multi-view, composition + abundance;
  dl_binner's E016/E031 learner and the SemiBin2/COMEBin ideas are the starting
  points);
- multi-resolution clustering;
- single-copy-marker-based bin selection, as in DAS Tool, Binette and SemiBin2,
  plus dl_binner's E023 and E032.

Rebuild cleanly rather than copying the old code. Gate: clearly above the floor,
and approaching SemiBin2 on dev NC.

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
  - ensemble candidate pools with marker-based selection;
  - better handling of fragmented genomes;
  - assembly-graph or read-link information;
  - long reads (CAMI III has them).
- A real-data check with CheckM2, and resource measurements.
- Product polish: GPU option, Conda packaging, documentation.
