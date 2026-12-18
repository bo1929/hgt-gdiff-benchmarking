# gdiff final stage (sketch + detect) — reproducibility note

Updated: 2026-12-18.

This covers only the **final gdiff run**: canonical sketch `k25-w29-h10-frac100` and probes-16 detect on selected and control pairs.

## Inputs per replicate

- `genomes/names.tsv`
- `sequences/genomes/genome_<name>.fasta`
- `selected_pairs.tsv`, `control_pairs.tsv`
- binary: `bin/gdiff-detect` (v0.10.0-rc)

## Final settings

- Sketch: `k=25, w=29, h=10, l=0, frac=1.0, sample-size=1000`, canonical, seed 0
- Detect: `--probes 16`, `-l 500`, `-b 3`, `--hdist-th 3`, `--sample-size 1000`, `--chisq 33.00051`, `--tail-prob 1`, `-t 1`, seed 0; core reporting and independent levels on
- Workers: 128

## Command

```bash
python run-gdiff-detect.py \
  --pairs both --workers 128 --threads 1 \
  --sketch-dir gdiff-sketch__k25-w29-h10-frac100 \
  --detect-dir results/gdiff-detect__k25-w29-h10-frac100-probes16 \
  --probes 16
```

Use `--condition <condition> --rep <rep>` to rerun one replicate; existing outputs are reused unless `--force` is passed.

## Outputs per replicate

- `gdiff-sketch__k25-w29-h10-frac100/` — `<genome>.skc`
- `results/gdiff-detect__k25-w29-h10-frac100-probes16/` — `params.json`, `<query>__<reference>.tsv`, `logs/`

## Downstream

Final relaxed gdiff ROC (both sides, positive-full 0.5, negative-zero 0.33):

```bash
.venv/bin/python scripts/gdiff_bp_metrics.py \
  --config k25-w29-h10-frac100-probes16 --relaxed --positive-side both \
  --outdir results/gdiff-roc-relaxed/k25-w29-h10-frac100-probes16
```

- Output: `results/gdiff-roc-relaxed/k25-w29-h10-frac100-probes16/metrics.tsv` and `points.tsv`.
- The strict (no threshold relaxation) gdiff ROC for the same configuration is kept at `results/gdiff-roc/k25-w29-h10-frac100-probes16/{metrics,points}.tsv`.
- Gene calls at 5% FPR: `scripts/gdiff_gene_calls_5fpr.py` and `scripts/gene_tree_error_calls.py` use `p_tail <= 0.024883` and >50% gene bp coverage.
- Final tables used by the figure: `analysis/`; see `analysis/README.md` and `analysis/ABSENT_GENES.md`.

## Resource timing

- final probes16 detect timings (parsed from replicate `/usr/bin/time -v` logs; detect only, sketches reused): `resource-use/gdiff-detect__k25-w29-h10-frac100-probes16/` (`per-job.tsv`, `summary.tsv`, `summary-by-size.tsv`)
- all-pairs N=64 timing (fresh sketch + detect, 256 workers): `resource-use/gdiff-allpairs-n64/` (`per-replicate.tsv`, `summary.tsv`); raw outputs/logs removed after timing
- see `resource-use/README.md`
