# gdiff: Zombi2 benchmarking
[![DOI](https://zenodo.org/badge/github/1502605834.svg)](https://doi.org/10.5281/zenodo.25422588)

Code, final analysis, and replicate data for comparing **gdiff** and **RANGER-DTL** on a ZOMBI2-simulated horizontal gene transfer (HGT) detection benchmarking.

Final figure: `analysis/figures/Figure3-mid.pdf`.

## Versions

| Tool / component | Version |
|---|---|
| ZOMBI2 simulator | [0.64.2](https://github.com/AADavin/ZOMBI2) |
| IQ-TREE | 3.0.1 |
| RANGER-DTL / OptRoot / OptResolutions | 2.0 / 2.0 / 1.0 |
| gdiff-detect | v0.10.0-rc |
| Python | 3.12.15 (`.venv/bin/python`; dependencies pinned in `requirements.txt`) |

## What is what

```text
gdiff-hgt-benchmarking/
├── analysis/            final figure, tables and R scripts (start at analysis/README.md)
├── replicate-data/      compressed replicate subset for GitHub (~145 MB; see below)
├── replicates/          full raw data: genomes, sequences, sketches, reconciliations, calls
├── results/             canonical score/ROC tables
├── resource-use/        CPU/memory/timing data and summaries
├── scripts/             final-analysis Python scripts (scripts/README.md)
├── ranger-pipeline/     RANGER pipeline scripts
├── docs/                final-stage reproducibility notes
├── bin/gdiff-detect     gdiff binary
├── run-gdiff-detect.py  gdiff sketch + detect runner
├── run-zombi-synthetic.py, genes-per-pair.py, select-pairs.py, truth.py, utils.py
├── requirements.txt     Python dependencies
└── .venv/               local Python environment (not tracked; install from requirements.txt)
```

Key outputs:

- `analysis/figures/Figure3-mid.pdf`: ROC, recall, F1 and resource panels.
- `analysis/data/`: plotted tables and derived metrics.
- `analysis/ABSENT_GENES.md`: gdiff detection of absent query genes (invisible to RANGER-DTL).
- `results/ranger-gene-scores/`: canonical RANGER scores and pre-jitter ROC.
- `results/gdiff-roc-relaxed/k25-w29-h10-frac100-probes16/`: final relaxed gdiff ROC.
- `results/gdiff-roc/k25-w29-h10-frac100-probes16/`: strict (no relaxation) gdiff ROC.
- `results/gene-truth/`: aggregate gene-truth tables.
- `resource-use/`: RANGER stage timings and gdiff timing summaries.

`replicates/<condition>/<rep>/` follows the simulated replicates: `genomes/`, `sequences/`, `species/`, pair-selection tables, `gene-truth.tsv`, and upstream RANGER/gdiff outputs.

## Pipeline

1. **Simulation**: [ZOMBI2](https://github.com/AADavin/ZOMBI2) 0.64.2; 50 replicates in 26 conditions (24 core, 24 HGT, 2 control); 1 Mb genomes, 0.92 coding, 920 genes × 1,000 bp. Target and control genome pairs are selected per replicate.
2. **RANGER-DTL**: IQ-TREE gene trees (GTR+G, UFBoot 1000, seed 1); OptResolutions (B=80, keep=10, timeout 120 s); OptRoot + Ranger-DTL (D=2, T=3, L=1; 64-rooting cap; 10 seeds) + AggregateRanger; projection, truth join, bp aggregation and ROC.
3. **gdiff**: canonical sketch `k25-w29-h10-frac100`; probes-16 detect (`-l 500 -b 3 --hdist-th 3 --sample-size 1000 --chisq 33.00051 --tail-prob 1 -t 1`, seed 0; core reporting and independent levels on); relaxed coverage thresholds `--pos-full 0.5`, `--neg-zero 0.33`.
4. **Final analysis**: 5% FPR operating points (RANGER score cutoff 0.6923; gdiff `p_tail <= 0.024883`), 1% FPR with RANGER epsilon tie-break (seed 20261216), recall/F1 by distance/gene-tree error, and resource panels.

- RANGER final stage: `docs/ranger-pipeline.md`
- gdiff final stage: `docs/gdiff-pipeline.md`
- Python scripts and defaults: `scripts/README.md`
- Final figure inputs and data: `analysis/README.md`

## Replicate data in GitHub

`replicate-data/` is a compressed subset of all 50 final-configuration replicates (~145 MB):

- metadata (pair tables, species, names, params/logs)
- per-replicate `gene-truth.tsv` (two compressed files)
- IQ-TREE gene trees
- gene-tree recovery maps/manifests
- OptResolutions resolutions
- final gdiff probes16 detect calls

Extract from the project root:

```bash
tar xzf replicate-data/metadata.tar.gz
```

## Reproduce the figure

For the Python scripts, use Python 3.12.15 and install dependencies with `pip install -r requirements.txt`.

From the project root:

```bash
Rscript analysis/scripts/Figure3-center.R
```

This reads only `analysis/data/` and writes `analysis/figures/Figure3-mid.pdf`.
