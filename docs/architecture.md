# Architecture

How the code is organised and the contracts between its parts. Keep this file
true: update it in the same commit as any change to a contract.

## Two packages, one boundary

| Package | Role | May read truth? |
| --- | --- | --- |
| `binner` (`src/binner/`) | The product: assembly + depth → bins. CLI `binner`. | **Never.** A test enforces that it never imports `binbench`. |
| `binbench` (`src/binbench/`) | The harness: dataset registry, truth, metrics, run log, sealed-test guard. CLI `binbench`. | Yes. It may import `binner` to run it. |

## The product pipeline

```
contigs.fna(.gz) ─┐
                  ├─ read + length filter ─ features ─ representation ─ clustering ─ selection ─ bins.tsv
depth.tsv ────────┘                         (composition,  (learned       (graph/density/  (marker-based,
                                             abundance)     embedding)     multi-resolution)  refinement)
```

Today only the first stages and a floor clustering exist (`baseline-hdbscan`).
The representation and selection stages are milestone 2 ([plan.md](plan.md)).

**Contracts:**
- **Contigs:** FASTA, ids unique and without whitespace. Multi-sample datasets
  prefix ids with the sample (`S1C123`).
- **Depth:** TSV with header `contig_id<TAB>sample...`; one row per contig;
  finite, non-negative mean depth.
- **Bins:** TSV `contig_id<TAB>bin_id` with a header. Unbinned contigs are
  absent. `binner.io.read_bins` also reads the CAMI binning format.
- **`run.json`:** written next to `bins.tsv`. It holds the full config, the
  config digest, the binner version, input SHA-256s, counts and stage timings.
- **Config:** a YAML file mapped onto `binner.pipeline.Config`. Unknown keys
  are errors. Every new behaviour enters as a key whose default keeps the old
  behaviour.

**Planned conventions:**
- Each expensive stage (features, embedding, clustering) writes its output to
  `runs/<id>/<stage>.npz`, keyed by the digest of its inputs and settings, so
  that later stages can be iterated without recomputing earlier ones.
- One `--threads` setting applies to every native library.
- Fixed seeds make runs deterministic on one machine.
- CPU first; GPU is optional later.

## The harness

- **Datasets (`binbench.datasets`).** YAML cards in `datasets/`. Prepared files
  live in `$BINNER_DATA/<id>/` (default `data/<id>/`) under the names in the
  card's `files` section. Usual names: `contigs`, `depth`, `truth`, and
  optionally `genome_sizes`.
- **Truth (`binbench.truth`).** A contig → genome table in TSV or CAMI binning
  format. Genome sizes are assembly-conditional by default. Contigs with no
  source genome use an empty genome id and count as contamination.
- **Metrics (`binbench.metrics`).** AMBER-style per-bin and per-genome tables,
  recovered-genome counts on the 50/70/90 × 5/10 grid, NC and MQ, and
  multi-split. Defined in [benchmarks.md](benchmarks.md).
- **Run log (`binbench.runlog`).** Every logged score appends one line to
  `results/runs.jsonl`: run id, time, label, dataset, role, Git commit and
  dirty flag, config digest and the metric summary. Full reports go to
  `runs/<id>/metrics.json`. Test datasets need a milestone reason and a clean
  tree, and also go to `results/test-ledger.jsonl`.

## Environments

`pixi.toml` declares the environments and `pixi.lock` pins them for osx-64 (the
owner's Intel Mac) and linux-64 (the VM and CI):
- `default`: the binner, the harness and dev tools.
- Third-party binners (SemiBin2, COMEBin, VAMB, MetaBAT2) and bio tools (read
  mapper, samtools, marker-gene calling) are added as separate pixi features or
  environments when milestone 1 needs them. They are never mixed into `default`
  if their dependencies conflict.

PyTorch 2.14 is available from conda-forge for both platforms. Add it when the
first learning code lands.
