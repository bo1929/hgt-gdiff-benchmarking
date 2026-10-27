#!/usr/bin/env python3
"""Top-p% pairs by T, with every non-S gene copy and its exact coordinates.

    replicates/<CONFIG>/<NN>/selected_pairs-top_p.tsv
    replicates/<CONFIG>/<NN>/selected_gene_details.tsv

Pairs are ranked by T (descending, ties broken by x then y) and the top p% kept
(PCT, or --pct). Both directions are walked: each gene copy whose relation to the
other genome is not plain S (Sx, T, Tx, D, Dx) gets a row, as does every copy
whose family is absent over there (A). A copy relating to several copies under
different labels gets one row per label.

Coordinates: a GFF row names the block it sits in via `copy`; the run's own
recovery map turns (family, copy) into the gene-tree id the homology tables use,
so every row resolves to one exact locus.
"""

from __future__ import annotations

import argparse
import collections
import math
import os
import sys
from pathlib import Path

try:
    from zombi2.genomes.nucleotide import read_nucleotide_genomes
    from zombi2.tree import read_newick
except ImportError:
    _env = Path.home() / "micromamba/envs/zombi2/bin/python"
    if _env.is_file() and Path(sys.executable) != _env:
        os.execv(str(_env), [str(_env), *sys.argv])
    raise

ROOT = Path(__file__).resolve().parent
REPLICATES = ROOT / "replicates"

PCT = 10.0
INCLUDE_S = True
PAIRS_OUT = "selected_pairs-top_p.tsv"
DETAILS_OUT = "selected_gene_details.tsv"

CATEGORY_ORDER = {"S": -1, "Sx": 0, "T": 1, "Tx": 2, "D": 3, "Dx": 4, "A": 5}
DETAIL_COLS = ["pair_rank", "owner", "corresponding", "family", "copy_id", "category",
               "seqid", "start", "end", "strand", "gene_bp", "n_partners", "partner_copies"]


def gid_order(copy: str) -> int:
    return int(copy.rsplit("_g", 1)[1])


def read_names(gdir: Path) -> dict[str, str]:
    path = gdir / "names.tsv"
    if not path.is_file():
        raise SystemExit(f"error: missing {path}")
    names: dict[str, str] = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_node, i_name = header.index("node"), header.index("name")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(i_node, i_name):
                names[f[i_node]] = f[i_name]
    return names


def read_pairs(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    if not path.is_file():
        raise SystemExit(f"error: {path} missing — run genes-per-pair.py first")
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [dict(zip(header, line.rstrip("\n").split("\t")))
                for line in fh if line.strip()]
    return header, rows


def read_fates(path: Path) -> dict[str, str]:
    fates: dict[str, str] = {}
    with open(path) as fh:
        fh.readline()
        for line in fh:
            node, fate = line.rstrip("\n").split("\t")[:2]
            fates[node] = fate
    return fates


def recovery_map(run: Path):
    tree, _ = read_newick((run / "species/species_complete.nwk").read_text(),
                          tip_fates=read_fates(run / "species/species_fates.tsv"))
    _, _, tip_of, _ = read_nucleotide_genomes(run / "genomes", tree)._recover()
    return tip_of


def gene_coords(gdir: Path, extant: dict[str, str], tip_of) -> dict[str, tuple]:
    """copy label (n<k>_g<id>) -> (seqid, start, end, strand), exact."""
    coords: dict[str, tuple] = {}
    unresolved = 0
    for node in extant:
        path = gdir / "gff" / f"genome_{node}.gff"
        with open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] != "gene":
                    continue
                attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
                gid = tip_of.get((int(attrs["family"]), int(attrs["copy"])))
                if gid is None:
                    unresolved += 1
                    continue
                label = f"{node}_g{gid}"
                if label in coords:
                    raise SystemExit(f"error: {label} resolved twice in {gdir.parent.name}")
                coords[label] = (f[0], int(f[3]), int(f[4]), f[6])
    if unresolved:
        raise SystemExit(f"error: {gdir.parent.name}: {unresolved} extant genes "
                         f"have no recovered copy id")
    return coords


def scan_homology(gdir: Path, partners: dict[str, set[str]]):
    present: dict[int, dict[str, list[str]]] = {}
    relations: dict[tuple[str, str], list[tuple[str, str]]] = collections.defaultdict(list)

    families = sorted((gdir / "homology").glob("homology_fam*.tsv"))
    if not families:
        raise SystemExit(f"error: no homology_fam*.tsv in {gdir / 'homology'}")

    for path in families:
        family = int(path.stem.split("fam")[1])
        with open(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")[1:]
            if not header:
                continue
            matrix: dict[str, list[str]] = {}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f and f[0]:
                    matrix[f[0]] = f[1:]

        column = {copy: i for i, copy in enumerate(header)}
        per: dict[str, list[str]] = collections.defaultdict(list)
        for copy in header:
            per[copy.split("_")[0]].append(copy)
        present[family] = per

        for gx, copies_x in per.items():
            wanted = partners.get(gx)
            if not wanted:
                continue
            for gy in wanted:
                copies_y = per.get(gy)
                if not copies_y:
                    continue
                cols = [column[cy] for cy in copies_y]
                for cx in copies_x:
                    cells = matrix.get(cx)
                    if not cells:
                        continue
                    for cy, j in zip(copies_y, cols):
                        label = cells[j] if j < len(cells) else ""
                        if label and label != "-":
                            relations[(cx, gy)].append((cy, label))
    return present, relations


def make_row(rank, owner, other, family, copy, category, coords, partners) -> list:
    coord = coords.get(copy)
    if coord is None:
        raise SystemExit(f"error: no coordinates for {copy}")
    seqid, start, end, strand = coord
    return [rank, owner, other, family, copy, category, seqid, start, end, strand,
            end - start + 1, len(partners), ";".join(partners)]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pct", type=float, default=PCT)
    ap.add_argument("--config", default=None)
    ap.add_argument("--base", default=None)
    ap.add_argument("--no-S", action="store_true",
                    help="omit S genes from the detail table")
    args = ap.parse_args()
    include_s = INCLUDE_S and not args.no_S
    if not 0 < args.pct <= 100:
        raise SystemExit("error: --pct must be in (0, 100]")

    include_s = INCLUDE_S and not args.no_S
    pattern = f"{args.config}/*" if args.config else "*/*"
    reps = sorted(p for p in REPLICATES.glob(pattern) if (p / "genomes/homology").is_dir())
    if args.base:
        reps = [p for p in reps if p.name == args.base]
    if not reps:
        raise SystemExit(f"error: no replicate dirs under {REPLICATES}")

    for rep in reps:
        gdir = rep / "genomes"
        header, rows = read_pairs(rep / "genes_per_pair.tsv")
        if not rows:
            print(f"{rep}: empty pair table", file=sys.stderr)
            continue

        ranked = sorted(rows, key=lambda r: (-int(r["T"]), r["x"], r["y"]))
        chosen = ranked[:max(1, math.ceil(args.pct / 100 * len(ranked)))]

        with open(rep / PAIRS_OUT, "w") as fh:
            fh.write("\t".join(["rank", *header]) + "\n")
            for i, r in enumerate(chosen, 1):
                fh.write("\t".join([str(i), *(r[h] for h in header)]) + "\n")

        names = read_names(gdir)
        lineage_of = {v: k for k, v in names.items()}
        tip_of_tip = {k: v for v, k in lineage_of.items()}
        partners: dict[str, set[str]] = collections.defaultdict(set)
        for r in chosen:
            gx, gy = lineage_of[r["x"]], lineage_of[r["y"]]
            partners[gx].add(gy)
            partners[gy].add(gx)

        coords = gene_coords(gdir, names, recovery_map(rep))
        present, relations = scan_homology(gdir, partners)

        out: list[list] = []
        for rank, r in enumerate(chosen, 1):
            gx, gy = lineage_of[r["x"]], lineage_of[r["y"]]
            for owner, other in ((gx, gy), (gy, gx)):
                owner_tip, other_tip = tip_of_tip[owner], tip_of_tip[other]
                for family, per in sorted(present.items()):
                    copies = per.get(owner)
                    if not copies:
                        continue
                    if other not in per:
                        for cx in sorted(copies, key=gid_order):
                            out.append(make_row(rank, owner_tip, other_tip, family, cx,
                                                "A", coords, ()))
                        continue
                    for cx in sorted(copies, key=gid_order):
                        by_label: dict[str, list[str]] = collections.defaultdict(list)
                        for partner_copy, label in relations.get((cx, other), ()):
                            by_label[label].append(partner_copy)
                        for label in sorted(by_label, key=lambda l: CATEGORY_ORDER.get(l, 9)):
                            if label == "S" and not include_s:
                                continue
                            out.append(make_row(rank, owner_tip, other_tip, family, cx,
                                                label, coords,
                                                sorted(by_label[label], key=gid_order)))

        with open(rep / DETAILS_OUT, "w") as fh:
            fh.write("\t".join(DETAIL_COLS) + "\n")
            for row in out:
                fh.write("\t".join(str(x) for x in row) + "\n")

        by_cat = collections.Counter(r[5] for r in out)
        print(f"{rep.parent.name}/{rep.name}: {len(chosen)}/{len(rows)} pairs · "
              f"{len(out)} gene rows · "
              + " ".join(f"{c}={by_cat[c]}" for c in CATEGORY_ORDER if by_cat[c]), flush=True)


if __name__ == "__main__":
    main()
