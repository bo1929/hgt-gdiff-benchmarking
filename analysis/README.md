# Analysis

Local analysis workspace for the final figures. Each R script reads TSV inputs and writes a PDF figure; no PNG outputs.

## Overall ROC

Data retrieved from the canonical project on calab_compute:

- RANGER-DTL: results/ranger-gene-scores/roc-true-side/points.tsv (unit=bp, condition=ALL, scope=target, side=both)
- gdiff probes16 relaxed: results/gdiff-roc-relaxed/k25-w29-h10-frac100-probes16/points.tsv (condition=ALL, scope=target)

Files:

- data/overall_roc_points.tsv: long-format ROC points (method, fpr, tpr, threshold)
- data/overall_metrics.tsv: one row per method (TPR at 1%/5% FPR; AUC retained for reference; for RANGER-DTL also `call_rule`/`call_fpr`/`call_tpr` for the nonS > 0.5 majority-call operating point)
- scripts/overall_roc.R: main version (dplyr + ggplot2 + patchwork), TSV -> figures/overall_roc.pdf
- scripts/overall_roc_facet_zoom.R: option using ggforce::facet_zoom (x 0-5%, y 0-0.75), TSV -> figures/overall_roc_facet_zoom.pdf

Both figures show:
- TPR at 1% and 5% FPR, marked on the curves and labelled in the zoom
- the relaxed gdiff point at the 10% tail-prob cutoff (p_tail = 0.10)
- simple legend: gdiff, RANGER-DTL
- no titles and no AUC

Open the script in RStudio with the project root as the working directory and run it.
## Gene recall at 5% FPR

Data: `data/gene_recall_5fpr.tsv`, per positive target gene copy (closest-partner truth; both sides).

Operating points, from the target base-pair ROC at 5% FPR:
- RANGER-DTL: score >= 0.6923 (FPR 0.049997)
- gdiff relaxed (probes 16): p_tail <= 0.024883 (FPR 0.050000)

Base-pair positive recall:
- RANGER-DTL: called positive gene contributes all `gene_bp`; uncalled contributes 0.
- gdiff relaxed: positive gene contributes `gene_bp` if coverage > 0.50, else actual covered bp.
- Recall_bp = sum(covered positive bp) / sum(positive gene bp) within each bin.

Distance-change axis: `|d_gene - d_species| / d_species * 100` in percent, absolute value.
Bins are 10 percentage points wide (0-10, ..., 90-100).

Files:
- `scripts/gene_recall_by_distance.R`: TSV -> `figures/gene_recall_by_distance.pdf` and `data/gene_recall_5fpr_bins.tsv`
- `data/gene_recall_5fpr_bins.tsv`: binned base-pair recall table with positive bp and covered bp

## Gene tree estimation error and base-pair weighted F1

Data: `data/gene_tree_error_f1_bins.tsv`, all target-pair genes (positive + negative; closest-partner truth).

Operating points from the target base-pair ROC at 5% FPR:
- RANGER-DTL: score >= 0.6923
- gdiff relaxed (probes 16): p_tail <= 0.024883

Base-pair contributions:
- RANGER-DTL: called genes contribute all `gene_bp`; uncalled genes contribute none.
- gdiff relaxed:
  - positive gene: effective covered bp = `gene_bp` if coverage > 0.50, else actual covered bp
  - negative gene: effective covered bp = 0 if coverage < 0.33, else actual covered bp

Per bin:
- `TP_bp = sum(effective covered bp of positive genes)`
- `FN_bp = sum(gene_bp - effective covered bp of positive genes)`
- `FP_bp = sum(effective covered bp of negative genes)`
- `F1_bp = 2*TP_bp / (2*TP_bp + FP_bp + FN_bp)`

nRF bins: `0`, `(0, 0.02]`, `(0.02, 0.05]`, `(0.05, 0.10]`, `(0.10, 0.20]`, `> 0.20`.
Total target genes with defined nRF: 1,305,834 (25,560 positive, 1,280,274 negative).

Files:
- `scripts/gene_tree_error_f1.R`: TSV -> `figures/gene_tree_error_f1.pdf`
- `data/gene_tree_error_f1_bins.tsv`: nRF bins with bp-level TP/FP/FN, recall, precision and F1
- `data/gene_tree_error_recall_bins.tsv`: nRF bins with positive-gene bp recall only
## Joint recall and F1 figure

`scripts/gene_recall_and_f1.R` stacks the base-pair weighted positive-gene recall and base-pair weighted F1 figures vertically, with a shared legend:

- `figures/gene_recall_and_f1.pdf`

Both panels use the same target-pair closest truth, 5% bp-FPR operating points (RANGER-DTL score >= 0.6923; gdiff relaxed p_tail <= 0.024883), and base-pair accounting. Positive-gene totals match exactly across the two panels: 25,506,298 positive bp, RANGER-DTL TP 11,611,000 bp, gdiff TP 15,854,001 bp. Recall is restricted to positive genes; F1 additionally uses negative genes.
## Figure3-mid

`scripts/Figure3-center.R` combines the analysis panels horizontally:

- left: overall target ROC with low-FPR zoom (ggforce::facet_zoom)
- middle top: base-pair positive-gene recall by distance change
- middle bottom: base-pair weighted F1 by gene tree error (nRF)
- right: compact resource panels (mean CPU time per N=64 replicate on top, log scale; mean peak memory use below), built from `scripts/resource_panels.R`; dots in both panels, x labels shown only once under the memory panel, and a small spacer separates this column from the recall/F1 column

Line styles:
- solid gdiff and RANGER-DTL: 5% FPR operating point
- dashed gdiff: 1% FPR operating point (real cutoff p_tail <= 0.0050427)
- dashed RANGER-DTL: 1% FPR via random epsilon tie-breaking (see below)

The middle recall subfigure carries the ggplot subtitle `5% FPR (- - 1% FPR)`; solid curves are 5% FPR and both dashed 1% FPR curves have point markers in both panels. The shared legend remains just gdiff and RANGER-DTL. The F1 panel y-axis was expanded to 0-0.7 to include the 1% FPR dashed curve.

The ROC panel also has an open black dot for the RANGER majority call (`nonS > 0.5`: FPR 0.1154, TPR 0.5795), labelled `S<0.5`. Because it is a threshold on the same nonS score, it sits on the RANGER ROC curve. The 10% tail-probability annotation uses a short red arrow to match gdiff; the RANGER annotation also uses a short black arrow.

RANGER 1% tie-breaking (not a deterministic threshold):
- RANGER's top score threshold (score >= 1.0) jumps from FPR 0 to FPR 0.02297; no threshold gives 1%.
- To avoid interpolating, uniform random epsilon (0 to 1e-8) was added to RANGER score=1.0 genes (seed 20261216), and the jittered threshold nearest 1% bp FPR was selected: threshold 1.00000000566, observed FPR 0.0100003, TPR 0.10527, 15,475 genes called (2,685 positive, 12,790 negative).
- This is an arbitrary tie-breaking realization, not a real RANGER cutoff; the dashed RANGER 1% curves are reproducible with the saved data but may vary under a different seed/jitter realization. Metadata: `data/ranger_1pct_jitter_info.tsv`.

ROC update with the same jitter:
- The RANGER ROC points were rebuilt using the same jittered scores, so the 1% marker is now an actual tie-broken point rather than a linear interpolation.
- Updated RANGER ROC metrics: AUC 0.8724699, TPR@1% 0.105268, TPR@5% 0.455221 (unchanged). gdiff ROC is unchanged.
- `data/overall_roc_points.tsv` and `data/overall_metrics.tsv` were updated accordingly.

Data added/updated:
- `data/gene_recall_1pct_bins.tsv`: gdiff and RANGER 1% recall bins
- `data/gene_tree_error_f1_1pct_bins.tsv`: gdiff and RANGER 1% F1 bins
- `data/ranger_1pct_jitter_info.tsv`: jitter seed/threshold/FPR/TPR metadata plus ROC AUC and TPR@1%
- `data/overall_roc_points.tsv`: RANGER points rebuilt with tie-break jitter; gdiff unchanged
- `data/overall_metrics.tsv`: RANGER ROC metrics updated

Output: `figures/Figure3-mid.pdf` (16 x 8.5 in; resource panels at right; font sizes ~1 pt larger for the narrower layout)

## Resource use

CPU-time comparison excluding projection/scoring, using summed per-job worker time (all per-job tools are single-threaded). The CPU panel shows **mean CPU time per N=64 replicate** on a log scale: RANGER-DTL total vs gdiff run on **all 4,032 directed pairs** (fresh sketch + probes-16 detect, 256 workers, 19 N=64 replicates, 0 failures).

Inputs:
- RANGER-DTL: IQ-TREE per-job timing, OptResolutions per-job timing, Ranger-DTL reconciliation cell timing
- gdiff: all-pairs sketch + probes-16 detect timing, measured at 256 workers (1 thread/job); 4,032 directions + 64 sketches per replicate

Files:
- `data/resource_gdiff_allpairs_n64.tsv`: per-replicate gdiff all-pairs timing (CPU s, CPU h, detect wall s)
- `data/resource_use_n64_allpairs.tsv`: plotted N=64 mean CPU values (RANGER components; gdiff all-pairs sketch + detect)
- `data/resource_use_n64.tsv` and `data/resource_use_by_size.tsv`: earlier per-pair reference tables (retained)
- `scripts/resource_panels.R`: shared N=64 CPU and memory panel definitions used by both `resource_use.R` and `Figure3-mid.R`
- `scripts/resource_use.R`: builds the N=64 CPU and memory panels and their vertical stack
- `figures/resource_use.pdf`: stacked vertically (3.4 x 8.0 in), no legend, no panel tags, no caption/footnote; top = mean CPU time per N=64 replicate (log scale); bottom = mean peak memory use (MB); x labels appear once under the bottom panel
- `figures/resource_memory.pdf`: standalone memory panel (3.4 x 4.0 in), dots
- `figures/Figure3-mid.pdf`: main figure with resource panels added as the right column
- CPU panel: mean CPU per N=64 replicate — RANGER-DTL **68,008.8 s = 18.89 CPU-h** (IQ-TREE 5.44 h + other stages 13.45 h); gdiff all-pairs **689.3 s = 11.49 CPU-min = 0.1915 CPU-h**; ratio **98.7×**. Direct labels show both values and the RANGER stage split.
- Memory panel: RANGER-DTL 67.0 MB (max known RANGER stage mean: IQ-TREE 63.8 MB, OptResolutions 67.0 MB; reconciliation RSS not logged); gdiff 20.8 MB; two dots only (RANGER-DTL, gdiff), labels 67.0 and 20.8
- `data/resource_memory_n64.tsv`: plotted N=64 memory values (RANGER-DTL max known stage, gdiff)
- `data/resource_memory_by_size.tsv`: per-job peak RSS for IQ-TREE, OptResolutions and gdiff detect across N

CPU details (N = 64, 19 replicates):
- RANGER-DTL mean per replicate: IQ-TREE 19,576.8 s (5.44 h) + OptResolutions/reconciliation 48,432.0 s (13.45 h) = 68,008.8 s (18.89 CPU-h); across 19 reps ~358.9 CPU-h.
- gdiff all-pairs mean per replicate: 689.3 s (11.49 CPU-min; 0.1915 CPU-h); across 19 reps 3.64 CPU-h. Per-replicate range 637.6–810.4 CPU-s.
- Ratio: 68,008.8 / 689.3 = **98.7×** more CPU for RANGER-DTL per replicate.
- RANGER IQ-TREE verification: mean sum_elapsed_s = 19,576.8 s/rep; mean user+sys = 19,578.3 s/rep; only ok jobs included.
- All gdiff pairs: 64 × 63 = 4,032 ordered directions per replicate (excludes self-pairs); 4,032 × 19 = 76,608 detect jobs plus 1,216 sketch jobs.
- gdiff all-pairs wall at 256 workers: total run **1m08s** for all 19 replicates; mean detect wall ~3.1 s/rep (runner wall including sketches/overhead ~3.6 s/rep). CPU time is the comparison metric and is worker-independent.
- RANGER full end-to-end wall was not logged (IQ-TREE/OptResolutions wall unavailable; reconciliation mean ~108 s/rep at 256 workers), so full RANGER wall cannot be reconstructed exactly. Use CPU time for the comparison.
- Excluding scoring/projection; unresolved OptResolutions timeout/retry cost is excluded from the averages.

## Memory

Figure: `figures/resource_memory.pdf` (and the lower resource panel of `figures/resource_use.pdf` and of `figures/Figure3-mid.pdf`); plotted values in `data/resource_memory_n64.tsv`. Dots show mean peak memory use per job at N=64 for RANGER-DTL and gdiff only. The RANGER-DTL point is 67.0 MB, the highest known RANGER stage mean (OptResolutions 67.0 MB; IQ-TREE 63.8 MB); reconciliation RSS was not logged. The gdiff point is mean detect-job RSS (per-replicate sketch+detect peak ~28.5 MB).

Per-job peak RSS (see `data/resource_memory_by_size.tsv`):
- IQ-TREE: mean 15.5 / 23.4 / 37.0 / 63.8 MB for N = 8/16/32/64; max 24 / 48 / 80 / 192 MB.
- OptResolutions: mean 20.2 / 24.5 / 36.0 / 67.0 MB; median 28 / 28 / 36 / 64 MB; outliers up to 512–1,391 MB.
- gdiff detect: mean ~20.8 MB; max ~26 MB; per-replicate sketch+detect peak ~27–29 MB.

Ranger-DTL reconciliation memory was not logged, and aggregate peak memory (concurrent workers × per-job RSS) was not measured for either method. Per-job memory is therefore similar in order of magnitude (~20–65 MB mean), unlike CPU time; RANGER's larger worker pools (up to 128 gene-tree and 256 reconciliation workers) imply a much larger aggregate memory footprint, but this remains unmeasured.
