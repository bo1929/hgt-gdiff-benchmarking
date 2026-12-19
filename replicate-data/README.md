# Replicate data

Compressed subset of the final replicates data for GitHub. All 50 canonical replicates; final configurations (RANGER D=2/T=3/L=1; gdiff k25-w29-h10-frac100-probes16).

Contents:

- `metadata.tar.gz`: selected/control pairs, selection summaries, genes per pair, species trees/fates, genome names, params and run logs
- `gene-truth_part1.tar.gz`, `gene-truth_part2.tar.gz`: per-replicate gene truth tables (25 replicates each)
- `gene-trees.tar.gz`: IQ-TREE gene trees (`fam*.nwk`)
- `gene-tree-maps.tar.gz`: copy recovery maps, manifests, tree-status and params
- `optresolutions-resolutions.tar.gz`: `OptResolutions` resolution trees
- `gdiff-detect-probes16.tar.gz`: final gdiff probes16 detect TSVs and params


Extract from the project root, e.g.:
```bash
tar xzf replicate-data/metadata.tar.gz
```

This bundle intentionally excludes the large raw directories: `genome/sequence FASTAs`, `gdiff sketches`, RANGER reconciliation reports, and per-replicate score tables.
