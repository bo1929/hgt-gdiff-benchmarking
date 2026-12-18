# Gene tree validation and exclusion policy

Input: inferred IQ-TREE trees under
`replicates/<condition>/<rep>/results/ranger-gene-trees__iqtree-gtrg-ufboot1000/`.

## Validation

A family tree is included when:

- a tree exists and parses as Newick
- the tree is unrooted-binary: root degree 2 or 3, other internal nodes degree 2
- the leaf set exactly matches the extracted FASTA labels
- for n >= 4, bootstrap support labels are present on the internal edges
- the family has at least 3 sequences

Rooted true gene trees were used only for an RF comparison, not for exclusion.
Normalized RF is reported in `tree-status.tsv`.

## Policy

- Include all valid trees with >= 3 sequences.
- Include 3-sequence trees even though IQ-TREE cannot run UFBoot on them.
- Exclude families with fewer than 3 sequences: 672 families.
- Exclude constant alignments with only one observed state: 4 families.
- Do not synthesize arbitrary trees for constant families.

Counts:

    total families: 46,987
    included:       46,311
    excluded:          676
      fewer_than_3_sequences: 672
      constant_alignment:       4

No malformed trees, leaf-label mismatches, non-binary trees, or missing-support
trees were found among the included set.

## Outputs

Per replicate:

    results/ranger-gene-trees__iqtree-gtrg-ufboot1000/tree-status.tsv

Central:

    resource-use/ranger-gene-trees__iqtree-gtrg-ufboot1000/validation/
    ├── tree-status.tsv
    ├── summary.tsv
    ├── excluded.tsv
    └── README.md

`tree-status.tsv` columns:

    condition, rep, family, status, reason, tree_present, leaves,
    fasta_copies, manifest_copies, bifurcating, support_labels,
    labels_match, rf_norm, true_found

