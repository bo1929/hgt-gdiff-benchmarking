# RANGER pipeline

## Stage 1: gene tree estimation

Script:
```
build-gene-trees.py
```

It extracts gene sequences from the current replicate GFFs and infers one
IQ-TREE gene tree per family. RANGER is not needed for this stage.

Parameters:

- IQ-TREE 3.0.1
- model GTR+G
- UFBoot 1000
- seed 1
- one IQ-TREE thread per family
- workers: 16 initial phase; 128 on resume

Outputs per replicate:

```
results/ranger-gene-trees__iqtree-gtrg-ufboot1000/
├── genes/fam<F>.fasta
├── trees/fam<F>.nwk
├── logs/fam<F>.log
├── recovery.tsv
├── manifest.tsv
├── params.json
└── build.log
```

## Recovery map

The GFF uses family/copy identifiers, e.g.:

```
family=1;copy=27
```

while gene trees and homology use recovered leaf IDs such as:

```
n7_g17
```

The recovery map is:

```
(family, copy) -> gid
```

It is generated from ZOMBI2's recovery of the genome run:

```
read_nucleotide_genomes(rep / 'genomes', tree)._recover()
```

The script saves the map as `recovery.tsv`.

IQ-TREE itself does not need the map; it only needs sequences and unique
labels. The map is used to make the labels match the homology tables, true
gene trees, and later RANGER `projection/truth`.

Run:
```
python ranger-pipeline/build-gene-trees.py --workers 16
```

