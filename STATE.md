# State — 2026-11-27

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

E044 is done ([note](experiments/E044-oral-standard-metric/README.md)). Pooled
Oral GSA, standard NC, 200 kb bins:
- dl_binner E040: 222 NC, including all 162 single-contig-capable genomes.
- SemiBin2: 150 NC, ahead on fragmented genomes (73 against 60).
- dl_binner under-groups, SemiBin2 over-merges, and their union is 253 NC.
- The old learner equals raw TNF + depth on contigs ≥ 2.5 kb.

D021 sets milestone 2's shape. The harness gained `nc_fragment_required`,
`min_contig_bp` and a dirty-flag fix.

## Current best and in flight

No binner of ours yet (reference numbers: `results/runs.jsonl`). Nothing runs.

## Cloud

Unchanged: the VM is stopped (30 GB boot disk) and the bucket holds about
90 GB. Credits expire 2027-01-12, so start milestone 1 steps 4–6 within a week.

## Next step: milestone 1, step 2 (E045)

Step 3 (protocol, published numbers, tool audit) is independent and can run in
parallel.

> Run E045 in the binner repo (milestone 1 step 2, docs/plan.md). First read
> STATE.md, AGENTS.md, docs/lessons.md and experiments/E044-oral-standard-metric/README.md.
> Question: can a truth-free marker-based selector harvest the complementarity
> E044 found (union 253 NC against 222)? This tests milestone 2's selection
> stage (D021) and lesson 2, locally, on `dlbinner-oral-pooled`.
> 1. Pools. Primary, reference-free: E032 post, SemiBin2 final and SemiBin2
>    pre-reclustering bins (data/dlbinner-oral-pooled/bins/). Secondary: E040
>    instead of E032. Keep candidate bins of every size.
> 2. Markers: E032's 107-family evidence, ../dl_binner/artifacts/e014-multiview-reconstruction/
>    inspection-20261019/verified/work/units/oral-dev5/refine/quality-evidence.json
>    (sha256 e8d44c1d…). Use CheckM-style completeness and contamination (distinct
>    families / 107, extra copies / 107). Mind partial genes split across contigs.
> 3. Selection: re-implement DAS Tool's scoring and iterative non-overlapping
>    selection with its defaults (paper, plus agent_context/tools_repo/DAS_Tool-master).
>    Add a Binette-style variant with its default contamination weight
>    (agent_context/tools_repo/Binette-main). Prototype in experiments/E045-*/.
> 4. Before selecting, write in the note:
>    - the union NC and a truth-assisted non-overlapping selection ceiling;
>    - this rule: keep if NC ≥ the midpoint between the better single output and
>      the union, with fragment-required NC ≥ 73 and single-capable NC ≥ 152;
>      drop if NC ≤ the better single output; otherwise modify.
> 5. Score each selection with binbench eval (labels E045-*), under the primary
>    protocol and --min-contig-bp 2500. Report NC by genome class, MQ, purity
>    and assigned fraction, plus the marker score's AUC for NC versus non-NC
>    candidates.
> 6. Write the note and verdict; update INDEX, plan, lessons and decisions as
>    needed. Commit and push.
> Then recommend the single strongest next research step, why, and its exact prompt.
