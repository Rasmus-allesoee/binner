# Decisions

Newest first. Record decisions that change direction, defaults or rules: the
decision, why, the alternatives considered, and when to revisit. Numbering
continues from dl_binner's D016, so every D-number is unique across both repos.

## D022 — 2026-11-28: Milestone 2 selects with DAS Tool-style marker scoring; effort goes to candidates

**Decision.**
- Milestone 2's selection stage is DAS Tool's trim-and-rescore selection,
  scored with SemiBin2's 107-family marker panel at DAS Tool's defaults.
- Binette-style intermediate bins and learned selection scores are not
  needed for now.
- Milestone 2's effort goes into candidate generation: intact long contigs,
  several grouping resolutions that join fragments, and marker-guided splits.

**Why.** E045 settles D021's revisit condition.
- On E032, SemiBin2 and SemiBin2 pre-reclustering bins, DAS Tool reaches 252
  NC (92 fragmented) and Binette 251. The union is 253 and the better single
  input 221.
- The marker score separates NC bins with AUC 0.985.
- The few misses are differences the markers cannot see.
- The ceiling of selection is the pool, not the score.

**Alternatives.**
- Binette's intermediate bins: no better here (two more single-capable, three
  fewer fragmented genomes), and about 10 times slower.
- CheckM2 estimates: heavier, and not needed while marker counts discriminate
  this well. Reconsider them on real assemblies.
- A learned selection score: E043's failed, and nothing now asks for one.

**Revisit** if selection over our own candidates falls clearly short of the
truth-assisted ceiling (`experiments/E045-marker-selection/ceiling.py`), or
if marker estimates degrade on real, non-gold-standard assemblies.

## D021 — 2026-11-27: Milestone 2 shape after E044

**Decision.**
- Do not port dl_binner's pipeline or its E031 learner as they are.
- Milestone 2 builds:
  - a simple representation (z-scored TNF + log depth) that a learned one must
    beat on E044's kNN diagnostic;
  - high-recall grouping;
  - marker-guided splitting;
  - intact long contigs as candidates;
  - marker-based selection over the whole candidate pool.
- First, E045 tests truth-free selection on the existing complementary bins.

**Why.** E044 resolves D020's revisit condition.
- The old pipeline's NC lead (222 against SemiBin2's 150) comes entirely from
  single-contig genomes.
- It trails SemiBin2 on fragmented genomes (60 against 73) because it
  over-splits.
- Its learner equals raw features on contigs ≥ 2.5 kb.
- SemiBin2 has the opposite failure (it merges), and the union reaches 253.

**Alternatives.**
- Port E031 → E023 → E032 and tune its grouping: this repeats dl_binner's
  15-experiment grouping loop on a representation that adds nothing.
- Wrap SemiBin2 and add only selection: possible as a baseline, but it is not
  our own method and keeps SemiBin2's purity problem.

**Revisit** if E045 shows that marker-based selection cannot harvest the
complementarity. Then a better selection signal comes before new grouping.

## D020 — 2026-11-27: No wholesale port of the old pipeline; measure first

**Decision.** Do not copy dl_binner's best pipeline (E027 features → E031
learner → E023 grouping → E032 selection, about ten experimental stages) into
this repo. First measure it and SemiBin2 on the standard metric (E044). Then
rebuild the parts that earn it, cleanly, in milestone 2.

**Why.** The pipeline's Oral lead came from single-contig genomes. On
fragmented genomes SemiBin2 was ahead. Its code spreads over many
experiment-specific subpackages. Copying it would import the clutter this repo
exists to avoid.

**Alternatives.** Port everything now and refactor later: high clutter risk,
and still unverified on the standard metric. Run the old code from `../dl_binner`
through an adapter: possible for E044 if it turns out cheap.

**Revisit** if E044 shows the old pipeline far ahead of SemiBin2 on NC genomes.

## D019 — 2026-11-27: Standard benchmark protocol and a sealed test suite

**Decision.**
- The headline metric is AMBER-style NC genome counts against truth.
- The default protocol is multi-sample binning with multi-split.
- The dev and test suites are separate, and test sets are sealed by the harness
  (`--milestone`, clean tree, ledger).

**Why.** dl_binner's R95 metric and its two over-used dev datasets hid the real
gap with SemiBin2 and left no untouched confirmation set ([lessons.md](lessons.md)).

**Alternatives.**
- Keep R95/T90: not comparable with any paper.
- Use CheckM2 only: biased between tools; it stays for real data.

**Revisit** after milestone 1 verifies the published protocols.

## D018 — 2026-11-27: pixi for environments

**Decision.** One `pixi.toml` and `pixi.lock` cover osx-64 and linux-64. Tools
with conflicting dependencies get separate pixi environments.

**Why.**
- dl_binner spent heavy effort on hand-made environment provenance (prefix
  hashes, admission receipts).
- A lockfile gives exact, cross-platform reproducibility for free.
- conda-forge provides PyTorch 2.14 for the Intel Mac.
- Bioconda supplies the bio tools.

**Alternatives.**
- conda environment files plus conda-lock: clunkier.
- uv/pip: no bioconda tools.

## D017 — 2026-11-27: Start a fresh repository; freeze dl_binner

**Decision.**
- Continue the project in this repository.
- dl_binner stays frozen beside it for history.
- On 2026-11-26/27 the two data disks were deleted (300 GB work and 512 GB
  taxonomy index). Small slow-to-rebuild inputs were archived first to
  `gs://dl-binner-archive-167650584170/keep-20261126/`.

**Why.**
- dl_binner's rules (AGENTS.md 70 KB, STATE.md 175 KB, per-experiment locks and
  admissions) limited it to about one observation every one to three days.
- Performance had not improved since E023.
- The idle disks cost about $2.75/day against credits that expire 2027-01-12.

**Alternatives.** Reset dl_binner in place: possible, but every search and
session would still wade through 43 experiments' scaffolding.

**Owner approval.** The owner proposed the fresh repository and approved
deleting both disks (2026-11-26 and 27).
