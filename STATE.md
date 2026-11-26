# State — 2026-11-27

Overwrite this file at the end of every session (≤ 60 lines).

## Where we are

**Milestone 0 (foundation) is done.** This repository replaced dl_binner today.
dl_binner is frozen at `../dl_binner`; its last state is on branch
`competitive-genome-assignment`. What now exists here:
- the harness (`binbench`): truth loading, AMBER-style metrics with the
  NC single/multi-contig split, a dataset registry, the run log and sealed test
  sets;
- a floor baseline (`configs/baseline-hdbscan.yaml`);
- 24 tests, CI, the docs and the agent rules.

No dataset is prepared yet, and there are no real results in this repo.

## Current best

None yet in this repo. dl_binner's best numbers use a different metric and are
not comparable ([docs/lessons.md](docs/lessons.md)). E044 gives the first
standard-metric reading.

## In flight

Nothing is running.

## Cloud

- **VM:** `dl-binner-cpu` is stopped and only its 30 GB boot disk remains
  (about $1.20/month).
- **Archive bucket:** about 90 GB (about $1.80/month), including
  `keep-20261126/`.
- **Data disks:** both were deleted on 2026-11-27.
- **Credits:** Free Trial credits expire 2027-01-12. Check the balance in
  the Cloud console; it is not recorded in this public repo.
- **gcloud:** the SDK and login now live in `~/.config/binner-gcp`
  ([docs/cloud.md](docs/cloud.md)).

## Next step: Milestone 1, step 1 (E044)

The question: on the standard metric, where do dl_binner's best Oral bins stand
against native SemiBin2, and is representation or grouping the weak part? The
step is local, with no cloud, and takes about an hour. The full milestone is in
[docs/plan.md](docs/plan.md).

Copy-ready prompt:

> Run E044 in the binner repo, milestone 1 step 1 of docs/plan.md. Read STATE.md,
> AGENTS.md and docs/lessons.md first.
> Goal: score dl_binner's best Oral outputs and native SemiBin2 on the same pooled
> CAMI II Oral gold-standard assembly with binbench's standard metrics, so we
> know where we really stand.
> 1. In ../dl_binner/artifacts (read-only), find:
>    - the pooled Oral GSA and its CAMI truth mapping (`e014-multiview-reconstruction/`);
>    - E032's Oral post partition (`e032-biological-candidate-selection/inspection/verified/work/oral-noGLM/select/result/post-partition.json`);
>    - E040's taxonomy-post partition;
>    - native SemiBin2's Oral bins (`e040-taxonomy-and-native-reference/inspection-20261122/semibin-oral/restored/work/native/contig_bins.tsv`).
>
>    dl_binner renamed contigs to source-blind ids. The id join is in
>    `e014-multiview-reconstruction/admission-v1/joins.sqlite`.
> 2. Prepare a dev dataset card `dlbinner-oral-pooled` (pooled single assembly,
>    10-sample depth, no multi-split) with converted truth and bins under
>    `data/`. Add a small conversion script to `experiments/E044-*/`.
> 3. Score all three outputs with `binbench eval` (labels E044-...). Report NC,
>    NC single/multi-contig, MQ, purity and assigned fraction, all with run ids.
> 4. If the embeddings are retained, compute the representation diagnostic: by
>    contig-length band, the fraction of each contig's k nearest neighbours from
>    the same genome, for dl_binner's E031 embedding and SemiBin2's. Otherwise
>    say what is missing.
> 5. Write `experiments/E044-*.md` with a verdict on what milestone 2 should
>    rebuild. Update docs/plan.md and docs/lessons.md if the result changes them.
>    Commit and push.
>
> After evaluating the results, recommend the single strongest next research
> step, explain why, and give me its exact prompt.
