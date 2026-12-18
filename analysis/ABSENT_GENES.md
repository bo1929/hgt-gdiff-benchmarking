# Absent query genes detected by gdiff

Date: 2026-12-18. Scope: all 50 canonical replicates.

**Absent query genes** = truth category A: the gene copy is present in the query genome but has no homolog in the reference genome. These genes are not visible to RANGER-DTL (no input/score; `ranger_present = 0` for all 10,527 A gene-pair rows).

**Detection rule:** gdiff at the 5% FPR operating point (`k25-w29-h10-frac100-probes16`; intervals with `p_tail <= 0.024883`) covering >50% of the gene's bp, the same gene-call rule used for positive genes in `gene_recall_5fpr.tsv`.

| Scope | A rows | Called | % rows | A bp | Called bp | % bp | Unique query copies | Called in >=1 pair | % copies |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Target pairs | 6,330 | 2,747 | 43.4% | 4,111,507 | 2,514,965 | 61.2% | 3,268 | 1,542 | 47.2% |
| Control pairs | 4,197 | 2,306 | 54.9% | 2,897,634 | 2,103,962 | 72.6% | 3,634 | 2,148 | 59.1% |
| All tested pairs | 10,527 | 5,053 | 48.0% | 7,009,141 | 4,618,927 | 65.9% | 6,537 | 3,650 | 55.8% |

Notes:
- A query gene can be tested against multiple reference genomes. "Rows" count each query-reference test; "unique query copies" count each query gene copy once (called if detected in at least one tested pair). 1,840 of 6,537 unique copies occur in >1 pair.
- RANGER-DTL has no score for any A gene; gdiff detects a substantial fraction at the same 5% FPR operating point.
