# Experiments

One note per experiment: `E###-short-slug.md`, numbered from **E044** (E001–E043
are in dl_binner), plus one line in [INDEX.md](INDEX.md). A note should fit on
about one page. If an experiment needs scratch code or notebooks, give it a
folder `E###-short-slug/` holding `README.md` (the note) and the code; move code
into `src/` only once the idea wins.

An experiment answers one question that can change what we build. Engineering
work (a new harness feature, a refactor) does not need a note; its commit message
is enough.

## Template

```markdown
# E### — Title

Status: planned | running | done (YYYY-MM-DD) · Verdict: keep | modify | drop | inconclusive
Branch: exp/E###-slug (if it touches src/) · Datasets: dev ids

## Question
What we want to know, why now, and which lesson or decision motivates it.

## Plan
What changes compared with the current default (config keys, code), and what we
measure. For expensive runs (> ~2 VM-hours or > ~$5): the result that means keep,
modify or drop, written before running, and the cost estimate.

## Results
Output of `binbench table --dataset ...` (run ids), plus short diagnostic notes.

## Verdict and next
What we conclude, what changed (default config, lessons, decisions), what next.
```

## Status words

- **keep:** merged and promoted, or retained as an option.
- **modify:** promising, needs a change.
- **drop:** does not help as tried. Say what was tried, so that a different
  version of the idea stays open.
- **inconclusive:** the data could not decide.
