#!/usr/bin/env python3
"""Per-replicate homology table: how many genes of each relation, per tip pair.

    replicates/<condition>/<rep>/genes_per_pair.tsv

One row per unordered pair of tips (x, y), columns:
    x  y  S  Sx  T  Tx  D  Dx  A_xy  A_yx

S/Sx/T/Tx/D/Dx come from zombi2's homology matrices
(genomes/homology/homology_fam<F>.tsv): the matrix entry (copy_i, copy_j) names
the relation between two copies, so a row counts the homologous COPY PAIRS of
that relation between the two genomes - with one copy per family per genome that is
exactly the gene count. The matrix is symmetric, so these columns are too.

A_xy / A_yx are the only asymmetric ones: genes in x whose family has no copy
at all in y (and the reverse). Counted at family level - a family present in y
is never absent, however many copies x carries.
"""

from __future__ import annotations

import collections
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPLICATES = ROOT / "replicates"

OUT_NAME = "genes_per_pair.tsv"
LABELS = ("S", "Sx", "T", "Tx", "D", "Dx")


def read_names(gdir: Path) -> dict[str, str]:
    """genomes/names.tsv: n<k> lineage -> tip label."""
    path = gdir / "names.tsv"
    if not path.is_file():
        raise SystemExit(f"error: missing {path}")
    names: dict[str, str] = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            i_node, i_name = header.index("node"), header.index("name")
        except ValueError:
            raise SystemExit(f"error: {path}: expected node/name columns, got {header}")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(i_node, i_name):
                names[f[i_node]] = f[i_name]
    if not names:
        raise SystemExit(f"error: {path}: no rows")
    return names


def build_table(gdir: Path) -> tuple[list[str], list[list[str]]]:
    names = read_names(gdir)
    nodes = sorted(names, key=lambda n: names[n])
    tips = {n: names[n] for n in nodes}

    # pair counts keyed by the two lineages, lower id first
    pairs: dict[tuple[str, str], collections.Counter[str]] = collections.defaultdict(
        collections.Counter)
    absent: collections.Counter[tuple[str, str]] = collections.Counter()  # directed
    seen: set[str] = set()

    families = sorted((gdir / "homology").glob("homology_fam*.tsv"))
    if not families:
        raise SystemExit(f"error: no homology_fam*.tsv under {gdir / 'homology'}")

    for path in families:
        with open(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")[1:]
            rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
        if not header:
            continue

        # column genome, keeping only tip lineages
        col_genome = [c.split("_")[0] for c in header]
        keep = [i for i, g in enumerate(col_genome) if g in tips]
        if len(keep) != len(col_genome):
            seen.update(g for g in col_genome if g not in tips)

        # rows are labelled with the copy id; align them to the header
        index = {c: i for i, c in enumerate(header)}
        copies = collections.Counter(col_genome[i] for i in keep)

        for row in rows:
            if not row or not row[0]:
                continue
            i = index.get(row[0])
            if i is None or i not in keep:
                continue
            gx, labels_row = col_genome[i], row[1:]
            for j in keep:
                gy = col_genome[j]
                if gx >= gy:
                    continue
                label = labels_row[j] if j < len(labels_row) else ""
                if label and label != "-":
                    pairs[(gx, gy)][label] += 1

        # absence: family has copies in gx and none in gy
        present = set(copies)
        for gx, n_copies in copies.items():
            for gy in nodes:
                if gy not in present:
                    absent[(gx, gy)] += n_copies

    if seen:
        print(f"  note: ignored {len(seen)} non-tip lineages in {gdir.parent.name}",
              file=sys.stderr)

    extra = sorted({lab for c in pairs.values() for lab in c} - set(LABELS))
    header_out = ["x", "y", *LABELS, *extra, "A_xy", "A_yx"]
    out: list[list[str]] = []
    for a in range(len(tips)):
        for b in range(a + 1, len(tips)):
            ga, gb = nodes[a], nodes[b]
            counts = pairs.get((ga, gb) if ga < gb else (gb, ga), {})
            out.append([tips[ga], tips[gb],
                        *(str(counts.get(lab, 0)) for lab in LABELS),
                        *(str(counts.get(lab, 0)) for lab in extra),
                        str(absent[(ga, gb)]), str(absent[(gb, ga)])])
    return header_out, out


def write_table(path: Path, header: list[str], rows: list[list[str]]) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", default=None)
    ap.add_argument("--run-dir", action="append", default=None,
                    help="one replicate directory (repeatable); overrides --condition")
    args = ap.parse_args()
    if args.run_dir:
        reps = [Path(x) for x in args.run_dir]
    else:
        if not REPLICATES.is_dir():
            raise SystemExit(f"error: no {REPLICATES}")
        pattern = f"{args.condition}/*" if args.condition else "*/*"
        reps = sorted(p for p in REPLICATES.glob(pattern) if (p / "genomes/homology").is_dir())
    if not reps:
        raise SystemExit(f"error: no replicate dirs with genomes/homology under {REPLICATES}")

    for rep in reps:
        gdir = rep / "genomes"
        header, rows = build_table(gdir)
        write_table(rep / OUT_NAME, header, rows)
        totals = {lab: sum(int(r[header.index(lab)]) for r in rows)
                  for lab in header if lab in LABELS}
        print(f"{rep.parent.name}/{rep.name}: {len(rows)} pairs, "
              + " ".join(f"{k}={v}" for k, v in totals.items())
              + f" -> {rep / OUT_NAME}", flush=True)


if __name__ == "__main__":
    main()
