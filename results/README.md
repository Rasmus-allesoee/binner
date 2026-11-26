# Results

Written by `binbench`; never edit by hand.

- `runs.jsonl`: one line per logged run (run id, time, label, dataset and role, Git commit and dirty flag, config digest, metric summary). `binbench table` turns it into a Markdown table.
- `test-ledger.jsonl`: one line per score of a sealed test dataset (milestone reason, commit). Every line here should match a milestone in `docs/decisions.md` or an experiment note.

Full reports (per-bin and per-genome tables) are in `runs/<run id>/metrics.json`, which is local and archived to the bucket when worth keeping.
