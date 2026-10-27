#!/usr/bin/env python3
"""Annotate selected genes with gdiff call coverage and substitution distances.

    replicates/<CONFIG>/<NN>/scored_genes.tsv
    replicates/<CONFIG>/scored_genes.tsv        (all replicates, `replicate` column)

Per gene row of selected_gene_details.tsv: the fraction of its span covered by at
least one gdiff call in the <owner>__<corresponding> map table, at each p_gamma
level, separately for low- and high-side calls. Adds substitutions/site distances
weighted by the run's realised per-lineage rates.
"""

from __future__ import annotations

import argparse
import bisect
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPLICATES = ROOT / "replicates"

LEVELS = (0.01, 0.001)
OUT_NAME = "scored_genes.tsv"
DETAILS = "selected_gene_details.tsv"
MAP_DIR = "gdiff-map-results"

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
    """``n5_g23`` -> n5, ``speciation_n4`` -> n4, ``duplication_n0`` -> n0."""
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
        """Cumulative substitution length, each edge at its child lineage's rate."""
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


def load_calls(path: Path) -> dict[str, dict[str, tuple[list, list]]]:
    """seq -> side -> (starts, intervals[start, end, p_gamma]), sorted by start."""
    per: dict[str, dict[str, list]] = {}
    with open(path) as fh:
        header = None
        for line in fh:
            if line.startswith("#"):
                continue
            if header is None:
                header = line.rstrip("\n").split("\t")
                col = {name: i for i, name in enumerate(header)}
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != len(header):
                continue
            seq = f[col["seq"]]
            entry = per.setdefault(seq, {"low": [], "high": []}).get(f[col["side"]])
            entry.append((int(f[col["start"]]), int(f[col["end"]]),
                          float(f[col["p_gamma"]])))
    out = {}
    for seq, sides in per.items():
        out[seq] = {}
        for side, ivs in sides.items():
            ivs.sort()
            out[seq][side] = ([iv[0] for iv in ivs], ivs)
    return out


def covered(ivs: list, starts: list, start: int, end: int, alpha: float) -> int:
    hi = bisect.bisect_right(starts, end)
    spans = []
    for s, e, pg in ivs[:hi]:
        if e < start or pg > alpha:
            continue
        spans.append((max(s, start), min(e, end)))
    if not spans:
        return 0
    spans.sort()
    total = 0
    cs, ce = spans[0]
    for s, e in spans[1:]:
        if s <= ce + 1:
            ce = max(ce, e)
        else:
            total += ce - cs + 1
            cs, ce = s, e
    return total + ce - cs + 1


def suffix(alpha: float, digits: int) -> str:
    return f"{round(alpha * 10 ** digits):0{digits}d}"


def read_multipliers(path: Path) -> dict[int, float]:
    if not path.is_file():
        return {}
    mult = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if len(header) < 2:
            return {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                mult[int(f[0])] = float(f[1])
    return mult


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


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--base", default=None)
    args = ap.parse_args()

    digits = max(len(str(a).split(".")[1]) if "." in str(a) else 0 for a in LEVELS)
    cols = [f"p_{side}_{suffix(a, digits)}" for a in LEVELS for side in ("lower", "upper")]

    pattern = f"{args.config}/*" if args.config else "*/*"
    reps = sorted(p for p in REPLICATES.glob(pattern) if (p / DETAILS).is_file())
    if args.base:
        reps = [p for p in reps if p.name == args.base]
    if not reps:
        raise SystemExit(f"error: no replicates with {DETAILS} under {REPLICATES}")

    combined: dict[Path, list] = {}
    out_header: list[str] = []
    for rep in reps:
        gdir = rep / "genomes"
        names = read_names(gdir / "names.tsv")

        sp_root = parse_newick((rep / "species/species_complete.nwk").read_text())
        cl_root = parse_newick(
            (rep / "sequences/clock_species_tree_complete.nwk").read_text())
        species, clock = Tree(sp_root), Tree(cl_root)

        time_len = edge_lengths(sp_root)
        clock_len = edge_lengths(cl_root)
        rate_of = {lab: clock_len[lab] / t for lab, t in time_len.items()
                   if t > 0 and lab in clock_len}
        stem_rate = cl_root.length / sp_root.length if sp_root.length else 1.0
        sp_w = species.weight(rate_of, stem_rate)

        # the species path, rate-weighted, must reproduce the clock tree exactly
        plain = clock.weight({}, 1.0)
        tips = sorted(species.tips)
        bad = sum(1 for i, a in enumerate(tips) for b in tips[i + 1:]
                  if abs(species.dist(a, b, sp_w) - clock.dist(a, b, plain)) > 1e-9)
        if bad:
            raise SystemExit(f"error: {rep.name}: {bad} species distances disagree "
                             f"with the clock tree — lineage rate map is wrong")

        trees: dict[int, Tree | None] = {}
        weights: dict[int, dict[int, float]] = {}
        mult = read_multipliers(rep / "sequences/family_multipliers.tsv")
        calls: dict[tuple[str, str], dict] = {}

        with open(rep / DETAILS) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            rows = [dict(zip(header, line.rstrip("\n").split("\t")))
                    for line in fh if line.strip()]

        out = []
        for row in rows:
            owner, other = row["owner"], row["corresponding"]
            key = (owner, other)
            if key not in calls:
                path = rep / MAP_DIR / f"{owner}__{other}.tsv"
                calls[key] = load_calls(path) if path.is_file() else {}
            table = calls[key].get(row["seqid"], {})
            start, end = int(row["start"]), int(row["end"])
            span = end - start + 1

            fracs = []
            for alpha in LEVELS:
                for side in ("low", "high"):
                    starts, ivs = table.get(side, ([], []))
                    bp = covered(ivs, starts, start, end, alpha) if ivs else 0
                    fracs.append(f"{bp / span:.4f}")

            su_species = species.dist(names[owner], names[other], sp_w)
            su_gene = None
            partners = [p for p in row["partner_copies"].split(";") if p]
            if partners:
                family = int(row["family"])
                tree = gene_tree(gdir, family, trees)
                if tree is not None:
                    if family not in weights:
                        weights[family] = tree.weight(rate_of, stem_rate)
                    ds = [tree.dist(row["copy_id"], p, weights[family]) for p in partners]
                    ds = [d for d in ds if d is not None]
                    if ds:
                        su_gene = min(ds) * mult.get(family, 1.0)

            fmt = lambda v: "NA" if v is None else f"{v:.6g}"  # noqa: E731
            out.append([*(row[h] for h in header), *fracs,
                        fmt(su_gene), fmt(su_species)])

        out_header = [*header, *cols, "su_gene", "su_species"]
        combined.setdefault(rep.parent, []).extend([rep.name, *r] for r in out)

        with open(rep / OUT_NAME, "w") as fh:
            fh.write("\t".join(out_header) + "\n")
            for row in out:
                fh.write("\t".join(row) + "\n")

        n_any = sum(1 for r in out
                    if any(float(x) > 0 for x in r[len(header):len(header) + len(cols)]))
        print(f"{rep.parent.name}/{rep.name}: {len(out)} genes, {n_any} with any coverage",
              flush=True)

    for parent, rows in combined.items():
        path = parent / OUT_NAME
        with open(path, "w") as fh:
            fh.write("\t".join(["replicate", *out_header]) + "\n")
            for row in rows:
                fh.write("\t".join(row) + "\n")
        print(f"{parent.name}: {len(rows)} genes combined -> {path}", flush=True)


if __name__ == "__main__":
    main()
