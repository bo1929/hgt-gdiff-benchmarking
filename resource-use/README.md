# resource-use

Canonical timing data for the final benchmark.

- `ranger-gene-trees__iqtree-gtrg-ufboot1000/`, `ranger-optresolutions__true-st__iqtree-gtrg-ufboot1000/`, `ranger-reconciliations__true-st__iqtree-gtrg-ufboot1000/` — RANGER stage per-job timing summaries; used for the CPU/memory panels.
- `gdiff-k25w29-probes16.log` — final probes16 gdiff run log (selected + control pairs).
- `gdiff-detect__k25-w29-h10-frac100-probes16/` — per-job timing parsed from the final probes16 replicate detect logs (`per-job.tsv`, `summary.tsv`, `summary-by-size.tsv`). These are **detect-only** timings; sketches were reused for that run (no sketch jobs/logs).
- `gdiff-allpairs-n64/` — separate all-pairs timing run for the N=64 resource comparison: 4,032 directed pairs per replicate, fresh sketch + detect, 256 workers. Contains `per-replicate.tsv` and `summary.tsv`; raw outputs/logs were removed after timing.

Final plotted resource values are in `analysis/data/` (`resource_use_n64_allpairs.tsv`, `resource_memory_n64.tsv`).
