# AGENTS.md

The only instruction file for coding agents. Claude Code reads it through
`CLAUDE.md`; Codex reads it directly. Edit it here only.

Keep it under 200 lines: when you add a rule, merge or remove another. Facts about
the project belong in `docs/`, and the current situation belongs in `STATE.md`.
This file is never a running log.

## What we are building

The strongest metagenomic genome binner we can make for human-associated
microbiomes, shown honestly on standard benchmarks against the best published
tools (SemiBin2, COMEBin, VAMB/TaxVAMB, GenomeFace, MetaBAT2). The owner's
intent, background and learning goals are in [docs/intent.md](docs/intent.md).

This repository replaced `dl_binner` on 2026-11-27. The old repository is
frozen at `../dl_binner` (GitHub `Rasmus-allesoee/dl_binner`). Read it for
history and evidence, and never write to it.

## Start of every session

1. Read `STATE.md`: where we are, what is running, the next step.
2. Before proposing a new direction, read [docs/lessons.md](docs/lessons.md),
   which distils 43 dl_binner experiments, and [docs/plan.md](docs/plan.md).
3. Run `git status`. Understand any uncommitted work before building on it.

## Map

| Path | Contents |
| --- | --- |
| `src/binner/` | The product: truth-free binning code and the `binner` CLI |
| `src/binbench/` | The harness: datasets, truth, metrics, run log, `binbench` CLI |
| `configs/` | Binner configs; `default.yaml` is the current best once one exists |
| `datasets/` | One card per dataset: role, source, protocol, history |
| `experiments/` | One short note per experiment, plus `INDEX.md` |
| `results/` | `runs.jsonl` and its closed parts `runs-*.jsonl` (every logged run), `test-ledger.jsonl` |
| `docs/` | intent, lessons, plan, benchmarks, architecture, cloud, decisions |
| `scripts/` | Small operational helpers (`gcp.sh`) |
| `data/`, `runs/`, `scratch/` | Local only, ignored by Git |

## How research works here

The loop is: question → quick test on dev data → note → decision.

- **Make coherent upgrades.** Prefer substantial upgrades backed by literature
  and our lessons over tiny tweaks. One experiment may change several related
  things if the note says so. Ablate only when a design choice or a causal claim
  depends on it.
- **Explore freely.** Distant ideas are welcome when they are cheap to try.
  Research audits look beyond binners, at adjacent and distant fields whose
  algorithms could transfer. Prototype in `experiments/E###-slug/`, where
  scratch code is fine, and move code into `src/` only when it wins.
- **Diagnose before building.** When recovery stalls, measure where it is lost
  before designing the next mechanism. Candidate places: assembly, eligibility,
  representation, clustering or selection.
- **State the decision rule first.** Before an expensive run (more than about 2
  VM-hours or $5), write in the experiment note which result means keep, change
  or drop. You may revise it, but say why, and never quietly after seeing results.
- **Spend in proportion to the decision.** Prove a point on the smallest subset
  of samples or sites that can show it, and pay for full sites only when the
  decision needs them. Prefer runs of a few hours. Weigh what a run teaches
  against its cost and the time left (credits end 2027-01-12).
- **Report everything.** Negative and null results get the same note as wins.

## Hard rules

1. **Test data is sealed.** Score `role: test` datasets only at milestones, from
   a clean commit, with `--milestone "<reason>"`. The harness enforces this and
   logs every access in `results/test-ledger.jsonl`. Never use test-set bins,
   truth or per-genome results to choose a design. A test set used for a
   decision becomes dev data: change its card and record why.
2. **Truth never enters the product.** `src/binner` must not import `binbench`
   (a test enforces this) or read benchmark truth or labels. Declared reference
   databases (for example marker HMMs, GTDB or models pretrained on reference
   genomes) are allowed, and may enter the default when they win (D048). Record
   their overlap with benchmark genomes as a limitation, and keep a reference-free
   configuration to report beside them.
3. **Numbers come from the harness.** Every number we report has a run id in
   the run log (`results/runs*.jsonl`). Label numbers from papers as published,
   with their source.
4. **Compare fairly.** Use the same datasets, protocol and evaluator for every
   method. Run baselines with their documented recommended settings. The
   headline is the NC genome count; also report MQ, purity, assigned fraction
   and runtime. Never choose a metric after seeing the results.
5. **Cloud money.** Use Google Cloud Free Trial credits only; they expire
   2027-01-12. Every VM job must stop the VM by itself when it ends or fails,
   with a maximum-runtime fallback ([docs/cloud.md](docs/cloud.md)). Stop or
   delete what you start. Ask the owner first before anything that could cost
   real money, delete data that cannot be regenerated, or publish outside this
   GitHub repository. Public tools, databases and model weights need no OK.
6. **Nothing big or secret in Git.** Never commit data, model weights,
   credentials or files over about 1 MB. They belong under `data/`, `runs/` or
   the archive bucket.

## Datasets and evaluation

- [docs/benchmarks.md](docs/benchmarks.md) defines the protocol and lists the
  dev and test suites. The cards in `datasets/` hold each dataset's details.
- **Headline metric: NC genomes.** These are genomes recovered by a bin with
  completeness > 90% and contamination < 5% against truth (AMBER-style), scored
  under the protocol the card names. Secondary metrics: MQ (> 50%, < 10%),
  bp-weighted purity, assigned fraction, runtime and memory.
- Run with `pixi run binbench run --dataset <id> --config configs/<x>.yaml --label E###-short`.
  Score external bins with `binbench eval`, and view results with `binbench table`.
- **Promoting a config.** A config replaces `configs/default.yaml` only if it
  wins NC on the dev suite overall, loses no large amount on any dev dataset,
  and has an entry in `docs/decisions.md`.

## Code

- **Environment.** Python 3.12 via pixi: `pixi install`, `pixi run test`,
  `pixi run lint`, `pixi run format`, `pixi run check`. Add dependencies with
  `pixi add` so that `pixi.lock` stays the single source of truth. Tools with
  conflicting dependencies (other binners) get their own pixi environment.
- **Quality bar.** Every module in `src/` has a docstring stating its purpose,
  inputs and outputs. Every behaviour has a test. `pixi run check` passes
  before any commit to `main`.
- **One code path per idea.** Delete losing ideas from `src/`; Git and the
  experiment note keep them. No per-experiment module copies, no dead flags.
- **Explicit configs.** Unknown keys are errors. New behaviour gets a config key
  whose default keeps the old behaviour until the new one is promoted.
- **File contracts between stages.** Stages exchange files with clear contracts
  ([docs/architecture.md](docs/architecture.md)), so expensive stages can be
  cached and reused.
- **Where to compute.** The Mac (Intel, little free disk) is for development and
  small runs. The Google Cloud VM is for full datasets.

## Records

Use only these record types. If something seems to need a new type of record,
put it in one of these instead.

- **`STATE.md`:** overwrite it at the end of every session. It holds the
  current best, what is in flight, cloud status, and the next step with a
  copy-ready prompt. Aim for about 60 lines, but treat that as a soft guide with
  a wide margin: never drop useful, valid information to meet it.
- **`experiments/E###-slug.md`:** one per experiment, using the template in
  `experiments/README.md`, plus a line in `INDEX.md`. Numbering continues from
  dl_binner's E043, so every E-number is unique across both repos.
- **`docs/decisions.md`:** newest first. One short entry for each decision that
  changes direction, defaults or rules. Numbering continues from D016.
- **`docs/lessons.md`:** add to it when an experiment teaches something durable.

## Git

- **When to commit.** Commit without asking once a logical unit of work is done
  and checks pass. Group related edits into one cohesive commit, not many tiny
  ones. Leave no uncommitted work at the end of a session.
- **Message format.** Use a lowercase prefix: `feat:`, `fix:`, `exp:`, `docs:`,
  `ops:`, `test:` or `refactor:`. The body has a `what changed` section and a
  `why` section, each followed by bullets with one bullet per line and no
  hard wrapping:

      what changed
      - one change per line

      why
      - one reason per line

- **Branches.** `main` always passes checks and holds the current best. Put
  experiments that touch `src/` on a branch named `exp/E###-slug`. Merge it if
  the idea is kept; otherwise push the branch and name it in the note.
- **Pushing.** Push to `origin` (public GitHub) at the end of every session,
  after checking that no data, secrets or account details (such as credit
  balances) are staged.

## Working with the owner

- **Who the owner is.** The research lead: an MSc biologist with deep
  metagenomics and binning experience (thesis: multi-sample binning
  benchmarks), learning deep learning by doing, and new to cloud and SSH.
- **Explaining.** When a new concept becomes relevant to a decision, explain
  it: what it is, why it matters here, its assumptions and its alternatives.
  Use plain language.
- **Candour.** Recommend the strongest next step, and say plainly when an old
  idea is no longer good.
- **Session end.** Close with a short summary and the next step's prompt; also
  put the prompt in `STATE.md`.
