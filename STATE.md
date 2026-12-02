# State — 2026-12-03

Overwrite this file at the end of every session. Aim for about 60 lines, but
never drop useful, valid information to meet that (AGENTS.md).

## Where we are

**M2 has its first real binner.** E049 made v0 the default (D028).
- *Milestone 1 (done, D026, D027).* Marker selection recovers 252 of a
  253-genome union (E045). The harness passes on Oral (E046). SemiBin2 leads
  tier 1 (E047):
  - multi-split Oral 156, GI 153, Skin 142;
  - MAM targets 52, 21 and 14, against ceilings of 87, 67 and 90.
  - COMEBin is deferred; its published 206 stands (E048).
- **E049** ([note](experiments/E049-v0-pipeline/README.md)): v0 is marker
  genes (SemiBin2's 107-family panel), z-scored TNF plus 4×-weighted log
  depth, 96 Leiden runs on an exact kNN graph, intact contigs ≥ 200 kb, and
  DAS Tool selection.
  - **NC on all contigs: 55, 21 and 21 (97)** against SemiBin2's 87 and the
    floor's 13. At ≥ 2 kb: 120 against 90. Purity is 94–99%; assigned
    fraction is 57–86%.
  - Runtime on the Mac: 3 to 14 min per target (markers are cached in
    `runs/cache/`).
  - All 48 reachable single-capable genomes are recovered.
  - Fragment-required genomes: 49 against SemiBin2's 53. M2's gate is not met
    yet.
  - Selection takes 97 of the pool's 105-genome ceiling, so **the pool is the
    limit**. It misses 87 reachable genomes:
    - 16 long-contig genomes. RBER with length node sizes never joins
      Mbp-scale contigs; 6 of them are mutual nearest neighbours, and
      SemiBin2 recovers all 6.
    - 13 contaminated genomes that splitting could fix.
    - 27 composition twins (strains); SemiBin2 also fails on these.
    - 31 short-contig genomes on Skin.
  - Selection lost 6 genomes to DAS Tool's N50 tie-break.

## Current best and in flight

- `configs/default.yaml` = `configs/v0.yaml` (digest `69243ae8fc1a`). Run
  ids: Oral `20261202T222650Z-ef80fe`, GI `20261202T222838Z-be1fa6`, Skin
  `20261202T223814Z-2eafc8`.
- The marker HMM is a declared reference in `data/refs/` (not in Git).
  `pixi run binbench refs` installs it from the semibin2 environment.
- Nothing in flight. The VM is stopped (its T4 stays attached, at no cost,
  until the next CPU job removes it).

## Cloud

- Credits until 2027-01-12; quotas 32 vCPUs, 1 GPU. The binner repo's VM jobs
  have used about $39. D026: credits go to our binner, with Spot for every
  job and external tools only when a claim needs them.
- Bucket 397 GB (about $8/month): the read mirror (254 GB, D025) and Oral's
  BAMs (45 GB). The owner chose to keep the BAMs (2026-12-02).
- **Owner, before 2027-01-12:** set a budget alert; decide on the bucket and
  the boot disk.
- Mac: about 55 GB free after the dl_binner artifact clean-up (2026-12-02).

## Next step

E050 grows v0's candidate pool where E049's loss table points (D028):
1. long-contig groups;
2. marker-guided splitting;
3. a size tie-break in selection.

Then check the winner on the multi-split dev sites on a Spot VM.

> Start E050 in the binner repo: grow v0's candidate pool where E049's loss
> table points (D028). First read STATE.md, AGENTS.md, docs/lessons.md (E049
> section), docs/plan.md (M2), docs/architecture.md, the E049 note with its
> ceiling.json and selection_loss.json, and src/binner. Branch
> exp/E050-pool-growth; Mac only; the three MAM targets (marker tables are
> cached in runs/cache).
> 1. Write experiments/E050 with the question, plan and decision rule before
> any scored run. Suggested rule: keep (merge; the new config becomes
> configs/default.yaml) if the summed NC on all contigs rises from 97 to at
> least 103 and no target drops by more than 2; otherwise modify, and drop
> any change that recovers no genome in its loss class. Report M2's gate
> (fragment-required NC ≥ SemiBin2's 53) separately.
> 2. Long-contig groups: candidates that RBER's length node sizes cannot
> block (joining two Mbp contigs costs 17–160 against an edge weight ≤ 1).
> Compare cheap options first in the experiment folder by how many of the 16
> long-contig genomes they make NC in the pool. Options: Leiden runs with
> unit or sqrt(length) node sizes added to the grid, or groups of
> mutually-near long contigs (≥ 100 kb) that share no marker family. Tests
> first for what moves into src/binner.
> 3. Marker-guided splitting of contaminated candidates (13 non-twin
> genomes; SemiBin2's reclustering idea): split candidates with duplicated
> markers inside the candidate, seeded by their median-family marker
> contigs, and add the parts as candidates.
> 4. Selection: a config key that breaks exact DAS Tool score ties by size
> before N50 (6 genomes lost to the tie-break). Its default keeps DAS Tool's
> rule until promoted.
> 5. Score with `binbench run` as in E049. Rerun the E049 ceiling.py and
> selection_loss.py (or copies in the E050 folder) and report, per loss
> class, how many genomes each change recovered.
> 6. Verdict, docs, STATE; commit, push; recommend the next step's prompt.
