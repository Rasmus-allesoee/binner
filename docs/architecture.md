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

Two methods exist (`binner.pipeline`, chosen by the config's `method`):
- `baseline-hdbscan`, the floor: z-scored log TNF and log depth, HDBSCAN.
- `v0` (E049), M2's first binner. Its stages and modules:
  - markers (`binner.markers`): pyrodigal genes and a pyhmmer search against
    a declared marker panel;
  - features: z-scored log TNF and log depth, the depth block weighted;
    or (`features: encoder`, E072; the default since D054) a contrastive encoder
    trained on the run's own contigs (`binner.encoder`, PyTorch on CPU), one model
    per sample, from each contig's two halves' depth: SemiBin2's recipe
    (`encoder_loss: hinge`, D053) or in-batch negatives (`ntxent`, E073, the default
    since D055); `encoder_members` models per sample (seeds `seed` onwards), as one
    embedding (`ensemble: concat`) or each with its own graph and Leiden grid and all
    clusters in one candidate pool (`ensemble: pool`, the default since D055); or
    (`features: file`) vectors from a file;
  - graph and clusterings (`binner.graph`): an exact kNN graph and a grid of
    Leiden runs;
  - candidate pool: every cluster with a marker gene from every run, plus
    every long contig alone, plus optionally (`long_groups_min_bp`,
    `binner.groups`) every group of long contigs formed by single linkage
    along the kNN graph with marker cannot-links, one set of groups per
    tolerance in `long_groups_tolerances` (E053: how many marker families
    may sit on two or more contigs of a group; 0, the default, is E050's
    strict rule), plus optionally (`taxonomy_candidates`, E055,
    `binner.taxonomy`, off by default) one candidate per species (and, with
    `taxonomy_ranks`, genus) and sample from a taxa file;
  - selection (`binner.select`): DAS Tool's `cherry_pick` with its defaults,
    or with exact score ties ranked by size before N50, or by misfit in the
    kNN graph, then size (`dastool_tie_break`: `size`, or `misfit`, E061's S4,
    joined in E062);
  - recruitment after selection (`binner.recruit`, E062; `recruit`, off by
    default):
    - *fusion:* non-selected pool candidates that are split-off pieces of a
      selected bin's genome join it. With `recruit_fusion: union` (E063,
      strain-aware), fusion is decided by recruitment first: a candidate joins
      the bin whose genome model explains most of its bp with the candidate
      removed. E062's depth-shape rule then adds pairs whose per-assembly EM
      depth agrees too;
    - *recruitment:* unbinned contigs, from `recruit_min_contig_length`
      (below `min_contig_length` too, read only for this step), join a bin
      when a likelihood test prefers it to every other bin and to background
      components. The test combines negative-binomial reads per depth column
      and 4-mer composition. Rejection is calibrated leave-one-bin-out on
      members and simulated fragments. `recruit_composition_alpha` (E063)
      adds a 4-mer typicality gate;
    - *the learned recruiter* (`recruit: learned`, `binner.learned`, E063): a
      softmax regression per sample over the sample's bins and background
      components, trained in numpy on v0's own bins with dynamic fragment
      views. It chooses the bin; the likelihood test must agree and find the
      depth typical. Held-out bins calibrate its rejection (D042: no
      PyTorch);
  - multi-split inputs (`binner.multisplit`, E051): with a sample separator
    and `multisplit` on, no candidate mixes samples and DAS Tool runs once
    per sample. `split-and-cluster` builds the graph, Leiden grid, seeds and
    long-contig groups per sample on features z-scored over all samples.
    With one sample it is the single-sample pipeline, bin for bin. E051 also
    had VAMB's `cluster-and-split` (one graph and grid over all samples,
    every cluster split by sample); E053 deleted it, because its extra
    genomes did not pay for its runtime.

  - the pooled pass (`binner.link`, `binner.pooled`, E065; `pooled: joint`,
    multi-split inputs only): a virtual co-assembly beside the per-sample
    bins:
    - *link:* contigs of all samples, of every length, are merged into
      *pieces* along exact overlaps of at least `pooled_min_overlap` bp. An
      overlap links two contigs only if it is unambiguous: all contigs that
      reach beyond an end agree, and no two of them come from one sample;
    - *bin:* the steps above run once more on the pieces as a single sample.
      A piece's depth in a sample is the bases its contigs received over its
      own length (per-assembly EM columns are averaged). Pieces of one
      contig enter the graph only from `pooled_single_min_bp`;
    - *join:* per sample, a pooled bin is added where the sample's own graph
      found no bin, and replaces the bins it overlaps if its marker quality
      (completeness − 5 x contamination) and its size are at least theirs.
      A pooled bin's contigs in several samples share one bin id
      (`pooled_<n>`), so a multi-split reader must split bins by sample, as
      the harness does;

  It has no learned representation. Its one learned step is the learned
  recruiter, a linear classifier of the run's own bins: E063 found that a
  two-hidden-layer network gains nothing over it.

**Contracts:**
- **Contigs:** FASTA, ids unique and without whitespace. Multi-sample datasets
  prefix ids with the sample (`S1C123`). The binner takes the separator as an
  input (`binner run --separator C`; `binbench run` passes the card's
  `split_separator`), and `run.json` records it. The sample is the id up to
  the first separator, as in the harness, SemiBin2 and VAMB.
- **Depth:** TSV with header `contig_id<TAB>sample...`; one row per contig;
  finite, non-negative mean depth.
- **Split depth** (`features: encoder`): a depth table whose columns come in
  pairs `<sample>_h1`, `<sample>_h2`: each contig's mean depth over its first
  `len // 2` bases and over the rest. `binner depth sample --halves` makes one
  sample's file from the same SAM as its depth (each mate's bases go to the half
  holding its alignment midpoint); `binner depth merge --halves` joins them.
  Cards name it `halves`.
- **Bins:** TSV `contig_id<TAB>bin_id` with a header. Unbinned contigs are
  absent. `binner.io.read_bins` also reads the CAMI binning format.
- **`run.json`:** written next to `bins.tsv`. It holds the full config, the
  config digest, the binner version, input SHA-256s and separator, counts,
  stage timings and, for `v0`, peak memory per stage (`peak_memory_mb`: the
  main process, and its largest finished child such as a Leiden worker) and
  per-sample and per-graph counts (`multisplit`). On Linux a child's peak
  includes the parent's memory at the time it was forked, so there the child
  figure is no measure of a Leiden worker; use the machine's memory log.
- **Config:** a YAML file mapped onto `binner.pipeline.Config`. Unknown keys
  are errors, and so are keys the chosen method does not use. The config digest
  covers only the method's own keys, so adding a method never changes an older
  config's digest. Every new behaviour enters as a key whose default keeps the
  old behaviour. Keys added to a method after its first logged runs are listed
  in `ADDED_KEYS`; at their default they are left out of the digest, so older
  runs keep the digest they were logged with (`run.json` still shows them).
- **Taxa file** (the taxonomy mode only; `binner run --taxonomy`, or the
  card's `taxonomy` file for `binbench run`): TSV, plain or gzipped, with the
  header `contig<TAB>family<TAB>genus<TAB>species` and one row per classified
  contig; an empty field means no taxon at that rank, and contigs not in the
  file have none. Names are compared as text within a rank. `binner taxa
  --metabuli` writes one from Metabuli's `classifications.tsv` (`--lineage
  1`), keeping only Bacteria and Archaea and applying Metabuli's long-read
  precision floors (no taxa below score 0.07, no species below 0.3). v0 reads
  the species column. A run with a taxa file records it in `run.json`
  (`inputs.taxonomy` with its SHA-256, `reference_assisted: true`), and
  `binbench table` marks it "(reference-assisted)": its numbers are never v0's
  reference-free headline.
- **The taxonomy mode** (D049) is `configs/taxonomy.yaml`: the default plus
  `taxonomy_split: genus` (`binner.taxonomy.split_bins`, E069). After the final
  join (and the pooled pass), each bin, per sample, keeps the genus holding most
  of its labelled bp, with its unlabelled contigs. Every other genus with at
  least `min_bin_bp` becomes a bin of its own, and smaller foreign groups leave
  the bin. Species candidates (`taxonomy_candidates`) are off in the mode; when
  set, the pooled pass gives each piece the label that holds most of its
  labelled bp (`piece_labels`).
- **The label recruiter** (`taxonomy_recruit`, D060, E076; on in the taxonomy
  mode, `binner.taxrecruit`) runs last, after the split, and only adds. Each
  unbinned contig of the encoder's pool goes to the nearest (bin, sample) piece
  of its own sample (cosine to the length-weighted centroid of each member's
  normalised block; pieces of at least 100 kb) if all five tests pass: it
  carries the piece's bp-majority species; it holds no marker family the piece
  already holds; its own-sample log depth lies within the 95th percentile of
  the piece's own members' robust deviations; the piece holds at least half of
  its binned 20 nearest same-sample neighbours; and it does not repeat the
  piece's sequence (minimap2 asm20: blocks of 300 bp or more at identity 0.9 or
  more covering at least 20% of it). It needs `features: encoder` or `file` and
  `multisplit`, and minimap2 (in the default environment). The run writes
  `taxonomy-recruits.tsv` (contig_id, bin_id), so the mode's bins without the
  recruiter are those bins minus that file.
- **Declared references:** files the binner may read that are not inputs, such
  as marker HMMs. They live in a refs folder: `binner run --refs`, or
  `$BINNER_REFS`, or for the harness `<data root>/refs`. Each is checked
  against the SHA-256 in its `binner.markers.Panel`, and none is committed.
  `binbench refs` installs SemiBin2's `marker.hmm` from the `semibin2`
  environment.
- **Marker cache:** `markers-<key>.tsv` in the cache folder (`binner run
  --cache`; the harness uses `runs/cache/`). The first line is
  `# binner marker cache v1 key=<key>`; then `contig_id<TAB>family`, one line
  per gene copy. The key hashes the contig ids and sequences, the panel's
  checksum and aliases, the coverage filter and the pyrodigal and pyhmmer
  versions. A changed input therefore never reuses a stale table.
- **`v0` diagnostics,** written next to `bins.tsv`:
  - `candidates.npz`: `ids`, `lengths`, `labels` (Leiden runs × eligible
    contigs, int32; in multi-split mode already split by sample, so no label
    spans samples), `runs` (percentile, bandwidth, resolution per run),
    `seeds` (contig indices), `has_marker` (per contig), `samples` (each
    contig's sample code, int32) and `sample_names`, and the candidates
    that are neither Leiden clusters nor single long contigs, as
    `extra_names`, `extra_offsets` and
    `extra_members` (contig indices of candidate k at
    `extra_members[extra_offsets[k]:extra_offsets[k + 1]]`).
    `binner.pipeline.load_pool` rebuilds the pool from it, in pipeline order.
    Pool candidates are named `L<run>.<label>`, `S.<contig index>`, for
    groups of long contigs `G.<i>` (tolerance 0) or `G<t>.<i>` (tolerance
    t), and for the taxonomy mode's species candidates `T<sample>.<label>`. Files from E049's runs lack the fields
    added in E050 (`has_marker`, `extra_*`), and older files those added in
    E051 (`samples`, `sample_names`).
  - `selection.tsv`: one row per bin, giving its source candidate, whether it
    was trimmed, contig count, size, N50, marker completeness and
    contamination, and its DAS Tool score.
  - `recruits.tsv` (with recruitment on): `contig_id`, `bin_id` and `how`
    (`fused` or `recruited`) for every contig recruitment added. `bins.tsv`
    already holds them; this file says which bins' contigs came from
    recruitment. `run.json`'s `stats.recruit` holds the fitted noise model,
    the calibrated margins (or the learned recruiter's thresholds) per length
    band, the 4-mer limits when the gate is on, and the counts.
  - with the pooled pass on, `selection.tsv`, `recruits.tsv` and
    `candidates.npz` describe the per-sample bins *before* joining;
    `bins.tsv` is the joined result. `pooled-selection.tsv` gives the pooled
    bins' marker quality over pieces, and `pooled.tsv` one row per pooled bin
    and sample: contigs, bp and the per-sample bins it replaced there.
    `run.json`'s `stats.pooled` holds the linking counts and the pass's own
    statistics.

**Conventions:**
- One `--threads` setting covers every stage: gene calls, kNN and Leiden
  workers. The results do not depend on it; tests check this.
- Leiden workers are also capped by memory (`binner.graph.leiden_workers`):
  each holds one graph at a time, about 175 bytes per edge at its peak
  (E051), and together they stay within 70% of physical memory. A graph over
  a whole multi-split site can have tens of millions of edges.
- Fixed seeds make runs deterministic on one machine.
- Expensive stages that do not depend on the config's later settings are
  cached by content key; today that is the marker table. Planned: features and
  embeddings the same way.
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
  dirty flag, config digest and the metric summary. Earlier lines sit unchanged in
  closed parts (`results/runs-<period>.jsonl`, E073), each under 1 MB; the harness
  reads the parts in name order, then `runs.jsonl`. Full reports go to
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
