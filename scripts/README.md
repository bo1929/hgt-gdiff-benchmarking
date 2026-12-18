# Scripts

Run from the project root with `.venv/bin/python`. Paths are resolved relative to this repository; no absolute paths are hard-coded.

Final-analysis chain:

- `build_gene_truth.py` — per-replicate gene truth; writes `resource-use/gene-truth/`
- `project_events.py` — reconciliation events to per-replicate `pairs.tsv`
- `join_ranger_truth.py` — per-replicate `gene-scores.tsv` + summary
- `build_bp_truth.py` — aggregate `results/ranger-gene-scores/bp-gene-scores.tsv`
- `ranger_true_side_roc.py` — `results/ranger-gene-scores/roc-true-side/` (true canonical pre-jitter ROC)
- `gdiff_bp_metrics.py` — final probes16 gdiff ROC; strict by default, `--relaxed` for the final relaxed ROC
- `gdiff_gene_calls_5fpr.py` — 5% FPR gene calls; default output `analysis/data/gene_recall_5fpr.tsv` (override with `--out`)
- `gene_tree_error_calls.py` — nRF/gene-call table; default output `analysis/data/gene_tree_error_calls.tsv` (override with `--out`)

Helpers: `add_distance_change.py`, `combine-gene-tree-phases.py`, `validate-gene-trees.py`, `summarize-gene-tree-timings.py`; `summarize-gdiff-timings.py` is a legacy timing helper.

Upstream RANGER/gdiff stages: `ranger-pipeline/` and `run-gdiff-detect.py`; see `docs/ranger-pipeline.md` and `docs/gdiff-pipeline.md`.
