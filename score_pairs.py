#!/usr/bin/env python3
"""Per-pair truth composition and called breadth, long format.

    replicates/<CONFIG>/<NN>/scored_pairs.tsv
    replicates/<CONFIG>/scored_pairs.tsv        (all replicates)

One row per (directional pair, side, p_gamma level, tolerance, category) with the
query genome's bp in that category (truth_bp) and the bp covered by calls
(called_bp). A call whose non-S/non-I content reaches `tol` percent of its length
contributes nothing to the S and I columns, so a call that is mostly real does not
inflate those.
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
OUT_NAME = "scored_pairs.tsv"
CATEGORIES = ("S", "Sx", "T", "Tx", "D", "Dx", "A", "I")
SIDES = ("low", "high")
LEVELS = (0.01, 0.001)
TOL_SI = (50,)
TOL_X = (50,)
SOFT = ("S", "I")
PROMOTE = ("T", "Tx", "Sx", "D", "Dx", "A")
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
            calls.append((f[idx["seq"]], int(f[idx["start"]]), int(f[idx["end"]]),
                          f[idx["side"]], float(f[idx["p_gamma"]])))
    return calls


def merge(ivs: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not ivs:
        return []
    ivs = sorted(ivs)
    out = [list(ivs[0])]
    for s, e in ivs[1:]:
        if s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def overlap(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> int:
    i = j = total = 0
    while i < len(a) and j < len(b):
        lo = max(a[i][0], b[j][0])
        hi = min(a[i][1], b[j][1])
        if lo <= hi:
            total += hi - lo + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return total


def segments(call: tuple[int, int], ivs: list, starts: list) -> dict[str, list]:
    """overlap of one call with each category's intervals."""
    s, e = call
    out: dict[str, list] = {}
    hi = bisect.bisect_right(starts, e)
    for a, b, cat in ivs[:hi]:
        if b < s:
            continue
        out.setdefault(cat, []).append((max(a, s), min(b, e)))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--base", default=None)
    args = ap.parse_args()

    pattern = f"{args.config}/*" if args.config else "*/*"
    reps = sorted(p for p in REPLICATES.glob(pattern) if (p / MAP_DIR).is_dir())
    if args.base:
        reps = [p for p in reps if p.name == args.base]
    if not reps:
        raise SystemExit(f"error: no replicates with {MAP_DIR} under {REPLICATES}")

    combined: dict[Path, list] = {}
    out_header = ["owner", "corresponding", "su_species", "query_len", "side",
                  "p_gamma", "tol_si", "tol_x", "category", "truth_bp", "called_bp"]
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
            pairs.append((path, names[owner_tip], names[other_tip], owner_tip, other_tip))

        labels: dict[tuple[str, str], dict[str, tuple]] = collections.defaultdict(dict)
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
            per_seq = labels.get((owner, other))
            if not per_seq:
                continue
            query_len = sum(chroms[owner].values())
            truth = {c: 0 for c in CATEGORIES}
            for ivs, _ in per_seq.values():
                for s, e, cat in ivs:
                    truth[cat] = truth.get(cat, 0) + e - s + 1

            calls = read_calls(path)
            su = species.dist(owner, other, sp_w)
            for side in SIDES:
                for alpha in LEVELS:
                    selected = [c for c in calls if c[3] == side and c[4] <= alpha]
                    all_merged: dict[str, list] = collections.defaultdict(list)
                    per_call = []
                    for seq, s, e, _, _ in selected:
                        entry = per_seq.get(seq)
                        if entry is None:
                            continue
                        seg = segments((s, e), entry[0], entry[1])
                        non_si = sum(b - a + 1 for cat, parts in seg.items()
                                     if cat not in SOFT for a, b in parts)
                        per_call.append((seq, s, e, e - s + 1, non_si))
                        all_merged[seq].append((s, e))
                    for seq in list(all_merged):
                        all_merged[seq] = merge(all_merged[seq])

                    # per-region coverage by every call, for the tol_x promotion
                    regions = []
                    for seq, (ivs, _) in per_seq.items():
                        m = all_merged.get(seq)
                        if not m:
                            continue
                        for a, b, cat in ivs:
                            cov = overlap([(a, b)], m)
                            if cov:
                                regions.append((cat, b - a + 1, cov))

                    for tol_si in TOL_SI:
                        soft: dict[str, list] = collections.defaultdict(list)
                        for seq, s, e, length, non_si in per_call:
                            if non_si * 100 < tol_si * length:
                                soft[seq].append((s, e))
                        for seq in list(soft):
                            soft[seq] = merge(soft[seq])
                        soft_bp = {}
                        for cat in SOFT:
                            total = 0
                            for seq, (ivs, _) in per_seq.items():
                                m = soft.get(seq)
                                if not m:
                                    continue
                                for a, b, c in ivs:
                                    if c == cat:
                                        total += overlap([(a, b)], m)
                            soft_bp[cat] = total

                        for tol_x in TOL_X:
                            called = {}
                            for cat in CATEGORIES:
                                if cat in PROMOTE:
                                    total = 0
                                    for c, length, cov in regions:
                                        if c != cat:
                                            continue
                                        total += length if cov * 100 > tol_x * length else cov
                                    called[cat] = total
                                else:
                                    called[cat] = soft_bp[cat]
                            for cat in CATEGORIES:
                                rows_out.append([
                                    owner_tip, other_tip,
                                    "NA" if su is None else f"{su:.6g}", str(query_len),
                                    side, f"{alpha:g}", str(tol_si), str(tol_x), cat,
                                    str(truth[cat]), str(called[cat])])

        combined.setdefault(rep.parent, []).extend([rep.name, *r] for r in rows_out)
        with open(rep / OUT_NAME, "w") as fh:
            fh.write("\t".join(out_header) + "\n")
            for row in rows_out:
                fh.write("\t".join(row) + "\n")
        print(f"{rep.parent.name}/{rep.name}: {len(rows_out)} rows", flush=True)

    for parent, rows in combined.items():
        path = parent / OUT_NAME
        with open(path, "w") as fh:
            fh.write("\t".join(["replicate", *out_header]) + "\n")
            for row in rows:
                fh.write("\t".join(row) + "\n")
        print(f"{parent.name}: {len(rows)} rows combined -> {path}", flush=True)


if __name__ == "__main__":
    main()
