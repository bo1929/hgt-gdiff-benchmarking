#!/usr/bin/env python3
"""Validate inferred gene trees and classify each family for RANGER.

Outputs per replicate:
    results/ranger-gene-trees__iqtree-gtrg-ufboot1000/tree-status.tsv

Outputs centrally:
    resource-use/ranger-gene-trees__iqtree-gtrg-ufboot1000/validation/
        tree-status.tsv
        summary.tsv
        excluded.tsv
        README.md
"""

from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONFIG = "ranger-gene-trees__iqtree-gtrg-ufboot1000"
RESULT = ROOT / "replicates"
OUT = ROOT / "resource-use" / CONFIG / "validation"
SUPPORT = re.compile(r"^[0-9.]+$")


class Node:
    __slots__ = ("name", "children")

    def __init__(self):
        self.name = ""
        self.children: list["Node"] = []


def parse_newick(text: str) -> Node:
    s = text.strip().rstrip(";")
    i = 0

    def sub() -> Node:
        nonlocal i
        node = Node()
        if i < len(s) and s[i] == "(":
            i += 1
            while True:
                node.children.append(sub())
                if s[i] == ",":
                    i += 1
                    continue
                i += 1
                break
        j = i
        while i < len(s) and s[i] not in ",():;":
            i += 1
        node.name = s[j:i].strip()
        if i < len(s) and s[i] == ":":
            i += 1
            while i < len(s) and s[i] not in ",():;":
                i += 1
        return node

    root = sub()
    if i < len(s):
        raise ValueError("trailing Newick text")
    return root


def leaves(node: Node, out=None):
    out = [] if out is None else out
    if not node.children:
        out.append(node.name)
    else:
        for c in node.children:
            leaves(c, out)
    return out


def internal(node: Node, root: bool = True):
    out = []
    if node.children:
        if not root:
            out.append(node)
        for c in node.children:
            out.extend(internal(c, False))
    return out


def splits(node: Node):
    all_leaves = set(leaves(node))
    ref = min(all_leaves) if all_leaves else ""
    out = set()

    def walk(n: Node, root: bool):
        under = set(leaves(n))
        if not root and n.children:
            side = under if ref not in under else all_leaves - under
            if 2 <= len(side) <= len(all_leaves) - 2:
                out.add(frozenset(side))
        for c in n.children:
            walk(c, False)

    walk(node, True)
    return out


def read_fasta_labels(path: Path) -> list[str]:
    return [line[1:].split()[0] for line in path.read_text().splitlines()
            if line.startswith(">")]


def check_rep(rep: Path):
    result = rep / "results" / CONFIG
    manifest = result / "manifest.tsv"
    rows = []
    if not manifest.is_file():
        return rows, {"condition": rep.parent.name, "rep": rep.name, "manifest": 0}
    for m in csv.DictReader(open(manifest), delimiter="\t"):
        family = f"fam{m['family']}"
        tree_path = result / "trees" / f"{family}.nwk"
        fasta_path = result / "genes" / f"{family}.fasta"
        log_path = result / "logs" / f"{family}.log"
        fasta_labels = read_fasta_labels(fasta_path) if fasta_path.is_file() else []
        m_copies = int(m["copies"])
        tree = None
        err = ""
        if tree_path.is_file() and tree_path.stat().st_size:
            try:
                tree = parse_newick(tree_path.read_text())
            except Exception as exc:
                err = f"parse_error:{exc}"
        if tree is None:
            reason = "missing_tree"
            txt = log_path.read_text() if log_path.is_file() else ""
            if "Only one state is observed" in txt:
                reason = "constant_alignment"
            elif len(fasta_labels) < 3:
                reason = "fewer_than_3_sequences"
            elif m.get("tree") == "skipped":
                reason = "fewer_than_3_sequences"
            elif err:
                reason = err
            rows.append({
                "condition": rep.parent.name, "rep": rep.name, "family": family,
                "status": "excluded", "reason": reason, "tree_present": 0,
                "leaves": "", "fasta_copies": len(fasta_labels),
                "manifest_copies": m_copies, "bifurcating": "",
                "support_labels": "", "labels_match": "", "rf_norm": "",
                "true_found": "",
            })
            continue
        tleaves = leaves(tree)
        n = len(tleaves)
        nonroot = internal(tree)
        bifurcating = True
        if not tree.children:
            bifurcating = False
        elif len(tree.children) not in (2, 3):
            bifurcating = False
        elif any(len(x.children) != 2 for x in nonroot):
            bifurcating = False
        support_count = sum(bool(SUPPORT.match(x.name)) for x in nonroot)
        labels_match = sorted(tleaves) == sorted(fasta_labels)
        support_ok = (n <= 3) or (support_count >= n - 3)
        reason = "included"
        status = "included"
        if err or not bifurcating:
            status, reason = "excluded", "malformed_or_nonbinary"
        elif not labels_match:
            status, reason = "excluded", "label_set_mismatch"
        elif not support_ok:
            status, reason = "excluded", "missing_bootstrap_support"
        elif len(fasta_labels) < 3:
            status, reason = "excluded", "fewer_than_3_sequences"
        true_path = rep / "genomes/gene_trees" / f"gene_tree_{family}_extant.nwk"
        rf_norm = ""
        true_found = int(true_path.is_file())
        if status == "included" and true_path.is_file() and n > 3:
            try:
                true = parse_newick(true_path.read_text())
                a, b = splits(tree), splits(true)
                rf = len(a ^ b)
                rf_norm = round(rf / (2 * (n - 3)), 4)
            except Exception:
                rf_norm = ""
        rows.append({
            "condition": rep.parent.name, "rep": rep.name, "family": family,
            "status": status, "reason": reason, "tree_present": 1,
            "leaves": n, "fasta_copies": len(fasta_labels),
            "manifest_copies": m_copies, "bifurcating": int(bifurcating),
            "support_labels": support_count, "labels_match": int(labels_match),
            "rf_norm": rf_norm, "true_found": true_found,
        })
    return rows, {"condition": rep.parent.name, "rep": rep.name, "manifest": 1}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    summaries = []
    reps = sorted(p for p in RESULT.glob("*/*") if (p / "results" / CONFIG / "manifest.tsv").is_file())
    for rep in reps:
        rr, info = check_rep(rep)
        rows.extend(rr)
        included = [r for r in rr if r["status"] == "included"]
        rf = [float(r["rf_norm"]) for r in included if r["rf_norm"] != ""]
        summaries.append({
            "condition": rep.parent.name, "rep": rep.name, "families": len(rr),
            "included": len(included),
            "excluded": sum(r["status"] == "excluded" for r in rr),
            "excluded_reasons": ";".join(f"{k}:{v}" for k, v in
                                           sorted(Counter(r["reason"] for r in rr if r["status"] == "excluded").items())),
            "mean_rf_norm": round(sum(rf) / len(rf), 4) if rf else "",
            "trees_present": sum(r["tree_present"] == 1 for r in rr),
            "bifurcating": sum(r["bifurcating"] == 1 for r in rr),
            "labels_match": sum(r["labels_match"] == 1 for r in rr),
        })
        per = rep / "results" / CONFIG / "tree-status.tsv"
        with open(per, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rr[0].keys()) if rr else [], delimiter="\t")
            w.writeheader(); w.writerows(rr)

    fields = ["condition", "rep", "family", "status", "reason", "tree_present",
              "leaves", "fasta_copies", "manifest_copies", "bifurcating",
              "support_labels", "labels_match", "rf_norm", "true_found"]
    with open(OUT / "tree-status.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    with open(OUT / "summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summaries[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(summaries)
    with open(OUT / "excluded.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader(); w.writerows(r for r in rows if r["status"] == "excluded")
    print("replicates", len(reps), "families", len(rows),
          "included", sum(r["status"] == "included" for r in rows),
          "excluded", sum(r["status"] == "excluded" for r in rows))


if __name__ == "__main__":
    main()
