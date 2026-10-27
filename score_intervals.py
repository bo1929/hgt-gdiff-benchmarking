#!/usr/bin/env python3
"""Annotate each gdiff interval with the truth categories it overlaps.

    replicates/<CONFIG>/<NN>/scored_intervals.tsv
    replicates/<CONFIG>/scored_intervals.tsv        (all replicates)

For every call in gdiff-map-results/<owner>__<corresponding>.tsv, the fraction of the
interval covered by each truth category (S, Sx, T, Tx, D, Dx, A, I) in the owner's
genome, plus the species substitution distance of the pair. Unmapped intervals
(d = NA, p_gamma = 0) are kept as calls.
"""

from __future__ import annotations

import argparse
import bisect
import collections
import os
import re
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

MAP_DIR = "gdiff-map-results"
OUT_NAME = "scored_intervals.tsv"
CATEGORIES = ("S", "Sx", "T", "Tx", "D", "Dx", "A", "I")
LINEAGE = re.compile(r"(n\d+)$")


class Node:
    __slots__ = ("name", "length", "children")

    def __init__(self):
        self.name = ""
        self.length = 0.0
        self.children: list[Node] = []


def parse_newick(text: str) -> Node:
    s = text.strip().rstrip(";")
    i = 0

    def sub() -> Node:
        nonlocal i
        node = Node()
        if s[i] == "(":
            i += 1
            while True:
                node.children.append(sub())
                if s[i] == ",":
                    i += 1
                    continue
                i += 1
                break
        j = i
        while i < len(s) and s[i] not in ",():":
            i += 1
        node.name = s[j:i].strip().strip("'\"")
        if i < len(s) and s[i] == ":":
            i += 1
            j = i
            while i < len(s) and s[i] not in ",()":
                i += 1
            node.length = float(s[j:i])
        return node

    return sub()


def lineage_of(name: str) -> str | None:
    if not name:
        return None
    if "_g" in name:
        return name.split("_g", 1)[0]
    m = LINEAGE.search(name)
    return m.group(1) if m else None


class Tree:
    def __init__(self, root: Node):
        self.root = root
        self.parent: dict[int, Node | None] = {}
        self.depth: dict[int, float] = {}
        self.tips: dict[str, Node] = {}
        stack = [(root, None, 0.0)]
        while stack:
            node, parent, d = stack.pop()
            self.parent[id(node)] = parent
            self.depth[id(node)] = d
            if not node.children and node.name:
                self.tips[node.name] = node
            for child in node.children:
                stack.append((child, node, d + child.length))

    def weight(self, rate_of: dict[str, float], default: float) -> dict[int, float]:
        w = {}
        stack = [(self.root, 0.0)]
        while stack:
            node, acc = stack.pop()
            w[id(node)] = acc
            for child in node.children:
                lin = lineage_of(child.name) or lineage_of(node.name)
                rate = rate_of.get(lin, default) if lin else default
                stack.append((child, acc + child.length * rate))
        return w

    def dist(self, a: str, b: str, w: dict[int, float]) -> float | None:
        na, nb = self.tips.get(a), self.tips.get(b)
        if na is None or nb is None:
            return None
        seen = set()
        node = na
        while node is not None:
            seen.add(id(node))
            node = self.parent[id(node)]
        node = nb
        while node is not None:
            if id(node) in seen:
                return w[id(na)] + w[id(nb)] - 2 * w[id(node)]
            node = self.parent[id(node)]
        return None


def edge_lengths(root: Node) -> dict[str, float]:
    out = {}
    stack = [root]
    while stack:
        node = stack.pop()
        if node.name and node.length > 0:
            out[node.name] = node.length
        stack.extend(node.children)
    return out


def read_names(path: Path) -> dict[str, str]:
    names = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_node, i_name = header.index("node"), header.index("name")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(i_node, i_name):
                names[f[i_name]] = f[i_node]
    return names


def read_fates(path: Path) -> dict[str, str]:
    fates = {}
    with open(path) as fh:
        fh.readline()
        for line in fh:
            node, fate = line.rstrip("\n").split("\t")[:2]
            fates[node] = fate
    return fates


def gene_tree(gdir: Path, family: int, cache: dict) -> Tree | None:
    if family in cache:
        return cache[family]
    for kind in ("extant", "complete"):
        path = gdir / "gene_trees" / f"gene_tree_fam{family}_{kind}.nwk"
        if path.is_file():
            cache[family] = Tree(parse_newick(path.read_text()))
            return cache[family]
    cache[family] = None
    return None


def gff_index(gdir: Path, extant, tip_of):
    """copy id -> (seqid, start, end, family); lineage -> {seqid: length}."""
    coords = {}
    lengths: dict[str, dict[str, int]] = {}
    for node in extant.values():
        path = gdir / "gff" / f"genome_{node}.gff"
        chrom = {}
        with open(path) as fh:
            for line in fh:
                if line.startswith("##sequence-region"):
                    _, seqid, _, ln = line.split()
                    chrom[seqid] = int(ln)
                    continue
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] != "gene":
                    continue
                attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
                gid = tip_of.get((int(attrs["family"]), int(attrs["copy"])))
                if gid is not None:
                    coords[f"{node}_g{gid}"] = (f[0], int(f[3]), int(f[4]),
                                                int(attrs["family"]))
        lengths[node] = chrom
    return coords, lengths


def family_table(path: Path):
    """per-lineage copy lists plus the label matrix for one family."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")[1:]
        if not header:
            return {}, None, None
        col = {c: i for i, c in enumerate(header)}
        per: dict[str, list[str]] = {}
        for c in header:
            per.setdefault(c.split("_")[0], []).append(c)
        rows = {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f and f[0]:
                rows[f[0]] = f[1:]
    return per, col, rows


def read_calls(path: Path):
    calls = []
    idx = None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            if idx is None:
                header = line.rstrip("\n").split("\t")
                idx = {k: i for i, k in enumerate(header)}
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != len(header):
                continue
            calls.append(f)
    return calls, idx


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--base", default=None)
    ap.add_argument("--tip-only", action="store_true",
                    help="drop calls that overlap intergenic sequence only")
    args = ap.parse_args()

    pattern = f"{args.config}/*" if args.config else "*/*"
    reps = sorted(p for p in REPLICATES.glob(pattern) if (p / MAP_DIR).is_dir())
    if args.base:
        reps = [p for p in reps if p.name == args.base]
    if not reps:
        raise SystemExit(f"error: no replicates with {MAP_DIR} under {REPLICATES}")

    combined: dict[Path, list] = {}
    out_header: list[str] = []
    for rep in reps:
        gdir = rep / "genomes"
        names = read_names(gdir / "names.tsv")

        sp_root = parse_newick((rep / "species/species_complete.nwk").read_text())
        cl_root = parse_newick(
            (rep / "sequences/clock_species_tree_complete.nwk").read_text())
        species = Tree(sp_root)
        tl, clk = edge_lengths(sp_root), edge_lengths(cl_root)
        rate_of = {k: clk[k] / v for k, v in tl.items() if v > 0 and k in clk}
        stem = cl_root.length / sp_root.length if sp_root.length else 1.0
        sp_w = species.weight(rate_of, stem)

        species_tree, _ = read_newick(
            (rep / "species/species_complete.nwk").read_text(),
            tip_fates=read_fates(rep / "species/species_fates.tsv"))
        _, _, tip_of, _ = read_nucleotide_genomes(gdir, species_tree)._recover()
        coords, chroms = gff_index(gdir, names, tip_of)

        pairs = []
        for path in sorted((rep / MAP_DIR).glob("*__*.tsv")):
            owner_tip, other_tip = path.stem.split("__")
            pairs.append((path, names[owner_tip], names[other_tip],
                          owner_tip, other_tip))

        labels: dict[tuple[str, str], dict[str, list]] = collections.defaultdict(dict)
        trees: dict[int, Tree | None] = {}
        weights: dict[int, dict[int, float]] = {}

        for path in sorted((gdir / "homology").glob("homology_fam*.tsv")):
            family = int(path.stem.split("fam")[1])
            per, col, rows = family_table(path)
            if not per:
                continue
            fam_tree = None
            for _, owner, other, _, _ in pairs:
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
                            fam_tree = gene_tree(gdir, family, trees)
                            if fam_tree is not None:
                                weights[family] = fam_tree.weight(rate_of, stem)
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

        rows_out = []
        for path, owner, other, owner_tip, other_tip in pairs:
            calls, idx = read_calls(path)
            if not calls:
                continue
            per_seq = labels.get((owner, other), {})
            su_species = species.dist(owner, other, sp_w)
            for f in calls:
                seqid = f[idx["seq"]]
                start, end = int(f[idx["start"]]), int(f[idx["end"]])
                entry = per_seq.get(seqid)
                if not entry:
                    continue
                ivs, starts = entry
                acc = {c: 0 for c in CATEGORIES}
                for s, e, cat in ivs[:bisect.bisect_right(starts, end)]:
                    if e < start:
                        continue
                    acc[cat] = acc.get(cat, 0) + min(e, end) - max(s, start) + 1
                span = end - start + 1
                if args.tip_only and acc["I"] == span:
                    continue
                rows_out.append([
                    owner_tip, other_tip, f[idx["side"]], f[idx["alpha"]],
                    f[idx["p_gamma"]], seqid, str(start), str(end), str(span),
                    f[idx["d"]], f[idx["delta"]],
                    "NA" if su_species is None else f"{su_species:.6g}",
                    *(f"{acc[c] / span:.3f}" for c in CATEGORIES),
                    max(CATEGORIES, key=lambda c: acc[c])])

        out_header = ["owner", "corresponding", "side", "alpha", "p_gamma", "seqid",
                      "start", "end", "interval_len", "d", "delta", "su_species",
                      *(f"frac_{c}" for c in CATEGORIES), "top_category"]
        combined.setdefault(rep.parent, []).extend([rep.name, *r] for r in rows_out)

        with open(rep / OUT_NAME, "w") as fh:
            fh.write("\t".join(out_header) + "\n")
            for row in rows_out:
                fh.write("\t".join(row) + "\n")
        print(f"{rep.parent.name}/{rep.name}: {len(rows_out)} calls", flush=True)

    for parent, rows in combined.items():
        path = parent / OUT_NAME
        with open(path, "w") as fh:
            fh.write("\t".join(["replicate", *out_header]) + "\n")
            for row in rows:
                fh.write("\t".join(row) + "\n")
        print(f"{parent.name}: {len(rows)} calls combined -> {path}", flush=True)


if __name__ == "__main__":
    main()
