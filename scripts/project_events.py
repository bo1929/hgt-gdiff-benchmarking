#!/usr/bin/env python3
"""Project Ranger reconciliations onto genome pairs.

    python3 project-events.py --config slower-intergenic --base 10

For every gene copy of the owner, records its relation to each copy of the
corresponding genome as the reconciliation event at their most recent common
ancestor: Speciation -> S, Duplication -> D, Transfer -> T.

Copies are identified exactly. Ranger only ever sees species labels, so the copies
of a species are indistinguishable in its output; instead of guessing their order
(which OptRoot's re-rooting makes arbitrary), the copy-labelled tree is re-rooted
at the edge that reproduces the tree Ranger was given, and nodes are paired by
structure. When several re-rootings are consistent the cell contributes fractions
rather than one label.
"""

from __future__ import annotations

import argparse
import collections
import re
from pathlib import Path

CONFIG = 'hgt_n16_d0_15_dense'
BASE = 'r01'
RECON_DIR = 'results/ranger-reconciliations__true-st__iqtree-gtrg-ufboot1000/reconciliations'
OUT = 'results/ranger-gene-scores__true-st__iqtree-gtrg-ufboot1000/pairs.tsv'
TRUTH = 'gene-truth.tsv'
PAIRS = 'selected_pairs.tsv'
COPY = re.compile(r'(n\d+)_g(\d+)')

EVENT = re.compile(r"(\S+) = LCA\[[^\]]*\]: (\w+), Mapping --> (\S+?)(?:, Recipient --> (\S+))?$")
COUNTS = re.compile(r"(\S+) = LCA\[[^\]]*\]: \[Speciations = (\d+), Duplications = (\d+), Transfers = (\d+)\]")
SUPPORT = re.compile(r"\)[0-9.]+(?=[:),;])")
SAMPLE = re.compile(r"\.s\d+$")
MAX_ROOTS = 64        # a cell cannot contribute more than this many placements


class Node:
    __slots__ = ("name", "length", "children")

    def __init__(self):
        self.name = ""
        self.length = 0.0
        self.children: list["Node"] = []


def parse(text: str) -> Node:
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
        while i < len(s) and s[i] not in ",():": i += 1
        node.name = s[j:i].strip()
        if i < len(s) and s[i] == ":":
            i += 1
            j = i
            while i < len(s) and s[i] not in ",()": i += 1
            node.length = float(s[j:i] or 0.0)
        return node

    return sub()


def leaves(node: Node, out: list[Node] | None = None) -> list[Node]:
    out = [] if out is None else out
    if not node.children:
        out.append(node)
    else:
        for child in node.children:
            leaves(child, out)
    return out


def species(name: str) -> str:
    return name.split("_")[0]


def canon(node: Node, label) -> str:
    if not node.children:
        return label(node)
    return "(" + ",".join(sorted(canon(c, label) for c in node.children)) + ")"


def adjacency(root: Node):
    adj: dict[int, list[tuple[Node, float]]] = collections.defaultdict(list)
    edges = []

    def walk(n: Node) -> None:
        for c in n.children:
            edges.append((n, c))
            adj[id(n)].append((c, c.length))
            adj[id(c)].append((n, c.length))
            walk(c)

    walk(root)
    return adj, edges


def reroot(adj, edge) -> Node:
    u, v = edge

    def build(node: Node, came_from: Node | None, length: float) -> Node:
        kids = [build(nxt, node, w) for nxt, w in adj[id(node)] if nxt is not came_from]
        if len(kids) == 1 and not node.name:
            kids[0].length += length          # suppress the degree-2 node
            return kids[0]
        out = Node()
        out.name = node.name
        out.length = length
        out.children = kids
        return out

    new_root = Node()
    new_root.children = [build(u, v, 0.0), build(v, u, 0.0)]
    return new_root


def match_canon(a: Node, b: Node, out: dict[int, Node]) -> None:
    out[id(a)] = b
    if not a.children:
        return
    pools = collections.defaultdict(list)
    for child in b.children:
        pools[canon(child, lambda n: species(n.name))].append(child)
    for child in a.children:
        key = canon(child, lambda n: species(n.name))
        if not pools[key]:
            return
        match_canon(child, pools[key].pop(0), out)


def parents(root: Node):
    par, depth = {}, {}
    stack = [(root, None, 0)]
    while stack:
        n, p, d = stack.pop()
        par[id(n)], depth[id(n)] = p, d
        for c in n.children:
            stack.append((c, n, d + 1))
    return par, depth


def lca(a: Node, b: Node, par, depth) -> Node | None:
    x, y = a, b
    while depth[id(x)] > depth[id(y)]:
        x = par[id(x)]
        if x is None:
            return None
    while depth[id(y)] > depth[id(x)]:
        y = par[id(y)]
        if y is None:
            return None
    while x is not y:
        x, y = par[id(x)], par[id(y)]
        if x is None or y is None:
            return None
    return x


def read_events(text: str) -> dict[int, tuple[int, int, int]]:
    events = {}
    for line in text.splitlines():
        m = COUNTS.search(line)
        if m:
            n = re.match(r"m(\d+)", m.group(1))
            if n:
                events[int(n.group(1))] = tuple(int(x) for x in m.groups()[1:])
                continue
        m = EVENT.search(line)
        if m:
            n = re.match(r"m(\d+)", m.group(1))
            if n:
                events[int(n.group(1))] = {"Speciation": (1, 0, 0),
                                           "Duplication": (0, 1, 0),
                                           "Transfer": (0, 0, 1)}[m.group(2)]
    return events


def echoed_tree(text: str) -> Node | None:
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if line.startswith("Gene Tree:") and i + 1 < len(lines):
            return parse(lines[i + 1].strip())
    return None


def project_family(recon_dir: Path, names: dict, family: str, resolutions: list[str], input_dir: Path | None = None):
    input_base = input_dir if input_dir else recon_dir
    copies = (input_base / f"fam{family}.leaves.txt").read_text().split()
    if not copies:
        return {}, "no copies"
    votes = collections.defaultdict(lambda: [0.0, 0.0, 0.0])
    partners = collections.defaultdict(lambda: collections.defaultdict(set))
    cells = ambiguous = 0
    cache: dict[int, tuple] = {}      # resolution -> (adjacency, [(edge, species canon)])
    pattern = re.compile(r"\.res(\d+)\.root(\d+)\.s1$")
    ordered = sorted((p for p in recon_dir.glob(f"fam{family}.res*.root*.s1")),
                     key=lambda p: (int(pattern.search(p.name).group(1)),
                                    int(pattern.search(p.name).group(2))))
    for stem in ordered:
        res = int(pattern.search(stem.name).group(1)) - 1     # run-ranger numbers them from 1
        if res < 0 or res >= len(resolutions):
            continue
        input_file = input_base / SAMPLE.sub(".input.txt", stem.name)
        if not input_file.is_file():
            continue
        lines = [l for l in input_file.read_text().splitlines() if l.strip()]
        if len(lines) < 2:
            continue
        given = parse(lines[1])
        text = stem.read_text()
        events = read_events(text)
        agg = stem.with_name(SAMPLE.sub(".agg.txt", stem.name))
        if agg.is_file():
            events = read_events(agg.read_text()) or events
        echo = echoed_tree(text)
        if not events or echo is None:
            continue

        if res not in cache:
            tree = parse(SUPPORT.sub(")", resolutions[res]))
            adj, edges = adjacency(tree)
            cache[res] = (adj, [(e, canon(reroot(adj, e), lambda n: species(n.name)))
                                for e in edges])
        adj, wanted = cache[res]
        want = canon(given, lambda n: n.name)
        roots = [reroot(adj, e) for e, c in wanted if c == want][:MAX_ROOTS]
        if not roots:
            return {}, "no rooting reproduces the tree Ranger was given"
        cells += len(roots)
        if len(roots) > 1:
            ambiguous += 1

        input_to_echo: dict[int, Node] = {}
        match_canon(given, echo, input_to_echo)

        for rooted in roots:
            copy_to_input: dict[int, Node] = {}
            match_canon(rooted, given, copy_to_input)
            par, depth = parents(rooted)
            by_copy = {n.name: n for n in leaves(rooted)}
            for i, a in enumerate(copies):
                if a not in by_copy:
                    continue
                owner = names.get(species(a))
                if owner is None:
                    continue
                for b in copies[i + 1:]:
                    if b not in by_copy:
                        continue
                    other = names.get(species(b))
                    if other is None:
                        continue
                    node = lca(by_copy[a], by_copy[b], par, depth)
                    if node is None:
                        continue
                    echoed_node = input_to_echo.get(id(copy_to_input.get(id(node))))
                    if echoed_node is None:
                        continue
                    m = re.match(r"m(\d+)", echoed_node.name or "")
                    counts = events.get(int(m.group(1))) if m else None
                    if not counts or sum(counts) == 0:
                        continue
                    total = sum(counts)
                    for (own, corr, me, them) in ((owner, other, a, b), (other, owner, b, a)):
                        cell = votes[(own, corr, me)]
                        for k, label in enumerate("SDT"):
                            cell[k] += counts[k] / total
                            if counts[k]:
                                partners[(own, corr, me)][label].add(them)
    return (votes, partners, cells, ambiguous), "ok"


def read_tsv(path: Path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if line.strip():
                yield dict(zip(header, line.rstrip("\n").split("\t")))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=CONFIG)
    ap.add_argument("--base", default=BASE)
    ap.add_argument("--rep-dir", default=None, help="explicit replicate directory")
    ap.add_argument("--recon", default=RECON_DIR)
    ap.add_argument("--res-dir", default=None, help="explicit resolutions directory")
    ap.add_argument("--input-dir", default=None, help="explicit dir with canonical input.txt and leaves.txt when reusing fixed rootings")
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--shards", type=int, default=1)
    args = ap.parse_args()

    rep = Path(args.rep_dir) if args.rep_dir else Path(__file__).resolve().parent.parent / "replicates" / args.config / args.base
    recon_dir = Path(args.recon) if Path(args.recon).is_absolute() else rep / args.recon
    res_dir = Path(args.res_dir) if args.res_dir else rep / 'results/ranger-optresolutions__true-st__iqtree-gtrg-ufboot1000/resolutions'
    input_dir = Path(args.input_dir) if args.input_dir else None
    dest = Path(args.out) if Path(args.out).is_absolute() else rep / args.out
    dest.parent.mkdir(parents=True, exist_ok=True)
    if args.shards > 1:
        dest = dest.with_name(f"{dest.stem}.shard{args.shard}{dest.suffix}")

    names = {}
    for line in (rep / "genomes/names.tsv").read_text().splitlines()[1:]:
        node, name = line.split("\t")[:2]
        names[node] = name

    allowed = set()
    for pair_file in (PAIRS, 'control_pairs.tsv'):
        if (rep / pair_file).is_file():
            for row in read_tsv(rep / pair_file):
                allowed.add((row["x"], row["y"]))
                allowed.add((row["y"], row["x"]))

    truth = collections.defaultdict(list)
    if (rep / TRUTH).is_file():
        for row in read_tsv(rep / TRUTH):
            for p in row["partner_copies"].split(";"):
                if p:
                    truth[(row["owner"], row["corresponding"], row["copy_id"])].append(
                        (p, row["category"]))

    for res_file in sorted(res_dir.glob('fam*.txt')):
        fam = res_file.stem[3:]
        if not fam.isdigit(): continue
        leaves = recon_dir / f'fam{fam}.leaves.txt'
        if leaves.exists(): continue
        trees = [line.strip() for line in res_file.read_text().splitlines() if line.strip()]
        if not trees: continue
        leaves.write_text(chr(10).join(f'{n}_g{g}' for n, g in COPY.findall(trees[0])) + chr(10))

    families = sorted({re.search(r"fam(\d+)\.", p.name).group(1)
                       for p in recon_dir.glob("fam*.res*.root*.s1")}, key=int)
    families = list(dict.fromkeys(families))
    if args.limit:
        families = families[:args.limit]
    if args.shards > 1:
        families = [f for i, f in enumerate(families) if i % args.shards == args.shard]

    header = ["owner", "corresponding", "family", "copy_id", "class", "n_partners",
              "partner_copies", "support", "n_rootings", "truth_categories",
              "su_gene", "su_species"]
    rows = []
    problems = 0
    cells_total = 0
    for done, family in enumerate(families, 1):
        if done % 50 == 0:
            print(f"  {done}/{len(families)} families", flush=True)
        res_file = res_dir / f"fam{family}.txt"
        if not res_file.is_file():
            problems += 1
            continue
        resolutions = [l for l in res_file.read_text().splitlines() if l.strip()]
        result, note = project_family(recon_dir, names, family, resolutions, input_dir)
        if note != "ok":
            problems += 1
            continue
        votes, partners, cells, ambiguous = result
        cells_total += cells
        for (owner, other, copy), counts in votes.items():
            if allowed and (owner, other) not in allowed:
                continue
            total = sum(counts)
            if total <= 0:
                continue
            for label, value in zip("SDT", counts):
                if value <= 0:
                    continue
                plist = sorted(partners[(owner, other, copy)][label])
                joined = ";".join(plist)
                cats = sorted({c for p, c in truth.get((owner, other, copy), [])
                               if p in set(plist)})
                rows.append([owner, other, family, copy, label, str(len(plist)),
                             joined, f"{value / total:.4f}", str(cells),
                             ";".join(cats) if cats else "NA", "NA", "NA"])
    rows.sort(key=lambda r: (r[0], r[1], int(r[2]), r[3], r[4]))
    with open(dest, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")
    print(f"{len(families)} families, {len(rows)} pair-class rows, {cells_total} cells, "
          f"{problems} problems -> {dest}")


if __name__ == "__main__":
    main()
