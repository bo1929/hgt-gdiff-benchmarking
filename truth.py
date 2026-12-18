#!/usr/bin/env python3
"""Shared truth-label construction, reusing score_pairs.py's logic.

Given a replicate and a list of directed (owner, other) tip pairs, build the
per-sequence filled truth intervals (S, Sx, T, Tx, D, Dx, A, I) exactly as
score_pairs.py does, then expose category bp counts and overlap helpers.
"""

from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import score_pairs as sp  # noqa: E402

CATEGORIES = ("S", "Sx", "T", "Tx", "D", "Dx", "A", "I")
POS = ("T", "Tx")
NEG = ("S", "Sx", "D", "Dx", "A")


def build(rep: Path, pairs: list[tuple[str, str]]):
    """Return labels, chroms, names, coords, species tree and its weights."""
    gdir = rep / "genomes"
    names = sp.read_names(gdir / "names.tsv")

    sp_root = sp.parse_newick((rep / "species/species_complete.nwk").read_text())
    species = sp.Tree(sp_root)
    sp_w = species.weight({}, 1.0)

    species_tree, _ = sp.read_newick(
        (rep / "species/species_complete.nwk").read_text(),
        tip_fates=sp.read_fates(rep / "species/species_fates.tsv"))
    _, _, tip_of, _ = sp.read_nucleotide_genomes(gdir, species_tree)._recover()
    coords, chroms = sp.gff_index(gdir, names, tip_of)

    labels: dict[tuple[str, str], dict[str, list]] = defaultdict(dict)
    trees: dict[int, object] = {}
    weights: dict[int, dict[int, float]] = {}

    for path in sorted((gdir / "homology").glob("homology_fam*.tsv")):
        family = int(path.stem.split("fam")[1])
        per, col, rows = sp.family_table(path)
        if not per:
            continue
        fam_tree = None
        for owner, other in pairs:
            oc = per.get(owner)
            if not oc:
                continue
            rc = per.get(other)
            for copy in oc:
                if not rc:
                    cat = "A"
                elif len(oc) == 1 and len(rc) == 1:
                    cat = rows[copy][col[rc[0]]]
                else:
                    if fam_tree is None:
                        fam_tree = sp.gene_tree(gdir, family, trees)
                        if fam_tree is not None:
                            weights[family] = fam_tree.weight({}, 1.0)
                    if fam_tree is None:
                        cat = "A"
                    else:
                        w = weights[family]
                        best, best_d = None, None
                        for cand in rc:
                            d = fam_tree.dist(copy, cand, w)
                            if d is not None and (best_d is None or d < best_d):
                                best, best_d = cand, d
                        cat = rows[copy][col[best]] if best else "A"
                coord = coords.get(copy)
                if coord is None or cat in ("-", ""):
                    continue
                labels[(owner, other)].setdefault(coord[0], []).append(
                    (coord[1], coord[2], cat))

    for (owner, other), per_seq in labels.items():
        for seqid, ivs in per_seq.items():
            ivs.sort()
            total = chroms[owner].get(seqid)
            filled, prev = [], 1
            for s, e, cat in ivs:
                if s > prev:
                    filled.append((prev, s - 1, "I"))
                filled.append((s, e, cat))
                prev = max(prev, e + 1)
            if total and prev <= total:
                filled.append((prev, total, "I"))
            per_seq[seqid] = (filled, [iv[0] for iv in filled])

    return labels, chroms, names, coords, species, sp_w


def category_bp(labels, chroms, owner: str, other: str) -> dict[str, int]:
    out = {c: 0 for c in CATEGORIES}
    per_seq = labels.get((owner, other), {})
    for ivs, _ in per_seq.values():
        for s, e, cat in ivs:
            out[cat] = out.get(cat, 0) + e - s + 1
    return out


def annotate_call(per_seq, seqid: str, start: int, end: int) -> dict[str, int] | None:
    """bp of one call overlapping each truth category, or None if seq unknown."""
    entry = per_seq.get(seqid)
    if entry is None:
        return None
    ivs, starts = entry
    import bisect
    acc = {c: 0 for c in CATEGORIES}
    for s, e, cat in ivs[:bisect.bisect_right(starts, end)]:
        if e < start:
            continue
        acc[cat] = acc.get(cat, 0) + min(e, end) - max(s, start) + 1
    return acc
