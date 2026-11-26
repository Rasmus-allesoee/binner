# Project intent

Condensed on 2026-11-27 from the owner's `PROJECT_INTENT.md` in dl_binner. Stale
operational details (UCloud, superseded decisions) were removed; the owner's goals,
background and working preferences are kept in their own terms.

## Purpose

Build our own high-performing metagenomic genome binner, aiming for
state-of-the-art performance on human-associated microbiomes, while learning
through development. Reproducibility, usability and honest claims are essential.
SOTA is an ambition that needs evidence, not a claim or a prescribed architecture.
A method that gives a meaningful improvement in a specific regime, exposes an
important trade-off or introduces a useful new approach is also a successful
outcome.

## Background

The owner has an MSc in Biology with a strong computational focus. The thesis
(Rasmus A. Nielsen, SDU, 2026) benchmarked eleven binners across multi-sample
workflows on a hadal sediment core. It gave practical experience with
metagenomic assembly, binning tools and their strategies, multi-sample binning,
strain resolution, simulated and real data, MAG quality assessment, taxonomy,
contamination and chimerism, benchmarking methodology, Snakemake and HPC. This
project builds on that expertise rather than recreating it.

## Why this project

1. **Continuity.** Binning is the owner's deepest area of knowledge, so a new
   binner compounds existing expertise.
2. **Deep learning.** Modern binners use representation learning,
   self-supervision, contrastive learning, VAEs, graphs, transformers and
   genome-language models. That makes binning a natural place to learn modern
   deep learning on a real scientific problem.
3. **Career.** Show the ability to understand a hard computational-biology
   problem, critique existing methods, form hypotheses, design and implement new
   methods, train and evaluate models, work with large data and compute,
   benchmark rigorously and produce research-quality, possibly publishable
   software. The aim points toward computational biology, biomedical AI,
   genomics and human health.

## Destination

A completed binning method of our own:
- a coherent motivation;
- a defined problem;
- an architecture justified by that problem;
- reproducible training and inference;
- rigorous comparison with existing methods;
- ablations where needed;
- resource measurements;
- an honest account of strengths and limits;
- evidence matching every claim.

## How the owner wants to work

The coding agent (Claude or Codex) is the primary research engineer and
technical guide. The owner does not write the implementation. The owner:
- defines and refines the scientific goal;
- brings biological and metagenomic knowledge;
- questions assumptions and interprets results;
- makes the high-level decisions together with the agent.

Understanding still matters. When a concept becomes relevant, explain what it
is, why it matters here, how it connects to the rest, what it assumes, what the
alternatives are and what the practical consequences are. Small toy examples
and diagrams are welcome when they genuinely help.

## Learning philosophy

Learning is just in time and driven by the research problem. Do not march
through a fixed curriculum such as MLP, then CNN, then VAE, then transformer.
If a VAE becomes important, teach VAEs then. Do not use a technique because it
is fashionable. The owner still wants to understand concepts that we end up not
using, and options should always be explored.

## Research philosophy

The final architecture, objective, input modalities, clustering strategy and the
roles of abundance, composition, taxonomy, assembly graphs and genome-language
models are all open. So are the exact datasets and benchmark design. Avoid a
"Frankenstein" model: every component, and every combination of components,
needs a reason to exist. The working pattern is observation → hypothesis →
experiment → evidence → updated design. Negative results are useful.

## Scientific standard

- Separate training, tuning and final evaluation.
- Avoid leakage.
- Use properly configured baselines.
- Distinguish representation gains from clustering gains.
- Use ground truth where it exists, and real data as well as simulated data.
- Test generalization across datasets.
- Report computational cost.
- Use ablations when needed.
- Never cherry-pick datasets, metrics, seeds or configurations.
- Never claim novelty or SOTA without evidence.

## Long-term product

The binner should be easy for people and AI agents to run and debug, with a
clear CLI, explicit input/output contracts, structured results and actionable
errors. Optional GPU execution and simple Conda installation are future goals.
Documentation should let a future agent understand what we are trying to do,
what was tried, what evidence exists, what was decided and why. It must never
become bureaucracy.
