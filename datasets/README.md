# Datasets

One YAML card per dataset, named `<id>.yaml`. `binbench datasets` lists them and
`binbench.datasets` validates them: unknown keys are errors, and the file name
must equal the id.

## Card fields

| Field | Meaning |
| --- | --- |
| `id`, `title` | Short id (also the data folder name) and a readable title |
| `role` | `dev` (free to use), `test` (sealed: milestone runs only, logged) or `excluded` |
| `status` | `planned` → `acquired` (downloaded) → `ready` (prepared files exist, checksums below) |
| `kind` | `simulated` or `real` |
| `source` | Official pages and archive URLs |
| `history` | How we (and dl_binner) have used it; this decides whether it is still untouched |
| `files` | Prepared files, relative to `$BINNER_DATA/<id>/`: `contigs`, `depth`, `truth`, optional `genome_sizes`, `split_depth` and `taxonomy` (a taxa file for v0's reference-assisted taxonomy mode, docs/architecture.md) |
| `protocol` | Scoring settings (others are errors): `min_bin_bp` (bin floor after any split), `min_contig_bp` (headline universe, normally 0), `secondary_min_contig_bp` (a second universe scored in the same run, normally 2000; absent = none), `split_separator` (multi-split: bins are split by sample and each genome is scored per sample; see below) |
| `published` | Published results on this dataset, with their sources |
| `notes` | Anything else that matters |

When a dataset becomes `ready`, add a `sha256` for each prepared file under
`files` or in `notes`, and the bucket path of the archived prepared inputs.

## Prepared layout

```
$BINNER_DATA/<id>/          (default: data/<id>/, ignored by Git)
  contigs.fna.gz            all contigs to bin; multi-sample ids look like S1C123
  depth.tsv                 contig_id + one column per sample
  truth.tsv                 contig_id, genome_id, length (empty genome = no source genome);
                            multi-split truth keeps CAMI's genome ids, and the harness
                            makes them per sample (S6|OTU_97.x) from the contig prefix
  genome_sizes.tsv          optional: genome_id, reference size
```

## Kinds of card

- **Gold-standard multi-split** (`cami2-<site>`): CAMI's per-sample gold-standard
  assemblies, concatenated. Truth comes from the simulation. A contig exists
  wherever one read pair landed, and contigs have no errors: the best case for
  any method.
- **MAM target** (`cami2-<site>-mam-s<n>`): one sample's gold-standard assembly
  with all samples mapped to it.
- **Real-assembly multi-split** (`cami2-<site>-megahit`, E066): the same reads
  assembled per sample by a real assembler (MEGAHIT, default settings), with
  contig ids `S<n>C<m>` as on the gold-standard sites. Truth is made by aligning
  each contig to its own sample's gold-standard contigs
  (`experiments/E066-real-assemblies/label.py`): a genome where one genome
  explains at least 90% of the contig clearly best, otherwise unknown (chimeric,
  ambiguous or unaligned). Unknown bp count against a bin's purity. Genome sizes
  are the labelled assembled bp (AMBER's rule), so NC here and on the
  gold-standard site are not the same quantity; compare *real* counts (a
  recovered copy holding 90% of the genome's length) across kinds.

## Rules

- A test set used for any design decision becomes dev data. Change its role and
  write the reason in `history` and in `docs/decisions.md`.
- Never edit prepared files by hand. Fix the preparation code and re-run it.
