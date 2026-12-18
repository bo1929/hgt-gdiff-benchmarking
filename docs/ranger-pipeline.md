# RANGER final stage (reconciliation) — reproducibility note

Updated: 2026-12-18.

This covers only the **final RANGER stage**: OptRoot → Ranger-DTL (10 seeds) → AggregateRanger for every resolution-rooting cell. Upstream gene trees and OptResolutions resolutions are already present and are not rerun here.

## Inputs per replicate

- `results/ranger-gene-trees__iqtree-gtrg-ufboot1000/` (IQ-TREE 3.0.1, GTR+G, UFBoot 1000)
- `results/ranger-optresolutions__true-st__iqtree-gtrg-ufboot1000/resolutions/` (OptResolutions 1.0, B=80, keep=10)
- `species/species_complete.nwk`

## Final settings

- Costs: **D=2, T=3, L=1** (fixed transfer cost, type 0)
- OptRoot: all optimal rootings, capped at **64 per resolution**
- Ranger-DTL: **10 seeds** (1–10) per cell; **Ranger-DTL 2.0 / OptRoot 2.0**
- Python: `.venv/bin/python`; run from the project root

## Command (canonical)

```bash
.venv/bin/python ranger-pipeline/reconcile-gene-trees.py --workers 128 --max-rootings 64 --samples 10
```

Use `--condition <condition> --rep <rep>` to rerun one replicate. `ranger-pipeline/reconcile-flat.py` is the cell-parallel equivalent (workers 256); it writes to the same output directory, so do not run both together.

## Outputs per replicate

`results/ranger-reconciliations__true-st__iqtree-gtrg-ufboot1000/reconciliations/`

- `fam<F>.res<r>.root<k>.s1` … `.s10`
- `fam<F>.res<r>.root<k>.agg.txt`

## Downstream (already produced; see `analysis/README.md`)

`scripts/project_events.py` → `pairs.tsv`; `scripts/join_ranger_truth.py` → `gene-scores.tsv`; `scripts/build_bp_truth.py` → `bp-gene-scores.tsv`; `scripts/ranger_true_side_roc.py` → `results/ranger-gene-scores/roc-true-side/`.

The pre-jitter ROC there is the true canonical RANGER result; the epsilon-jittered version in `analysis/data/` is for plotting convenience only.
