#!/usr/bin/env python3
"""Annotate every gdiff call with the truth categories it covers.

    replicates/<condition>/<rep>/<tag>-calls.tsv
    replicates/<condition>/<rep>/<tag>-pair-truth.tsv
    replicates/<condition>/<tag>-calls.tsv
    replicates/<condition>/<tag>-pair-truth.tsv

Whole-sequence detect rows (threshold = NA) are dropped. Intergenic truth is
kept as I and is excluded downstream.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import truth  # noqa: E402

REPLICATES = ROOT / "replicates"
CATS = truth.CATEGORIES
PAIRS_FILE = "selected_pairs.tsv"
CONTROL_FILE = "control_pairs.tsv"


def read_pairs(path: Path) -> list[tuple[str, str]]:
    if not path.is_file():
        return []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ix, iy = header.index("x"), header.index("y")
        return [(f[ix], f[iy])
                for f in (line.rstrip("\n").split("\t") for line in fh if line.strip())]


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


def read_calls(path: Path) -> list[dict]:
    rows = []
    header = None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header = fields
                continue
            if len(fields) != len(header):
                continue
            rows.append(dict(zip(header, fields)))
    return rows


def num(value, default=float("nan")) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", default=None)
    ap.add_argument("--rep", default=None)
    ap.add_argument("--calls-dir", default="results/gdiff-detect__k25-w25-h10-frac100")
    ap.add_argument("--score-col", default="p_tail")
    ap.add_argument("--tag", default="detect")
    ap.add_argument("--pairs", choices=("selected", "control", "both"), default="both")
    args = ap.parse_args()

    conditions = ((args.condition,) if args.condition else
                  tuple(sorted(p.name for p in REPLICATES.iterdir()
                               if p.is_dir() and any(x.is_dir() for x in p.iterdir()))))
    call_header = ["replicate", "owner", "corresponding", "pair_type", "seqid",
                   "start", "end", "interval_len", "side", "score", "d",
                   *(f"bp_{c}" for c in CATS), "top_category"]
    truth_header = ["replicate", "owner", "corresponding", "pair_type", "query_len",
                    "time_species", *(f"truth_{c}" for c in CATS)]
    for cfg in conditions:
        rep_root = REPLICATES / cfg
        if not rep_root.is_dir():
            continue
        combined_calls, combined_truth = [], []
        for rep in sorted(p for p in rep_root.iterdir() if p.is_dir()):
            if args.rep and rep.name != args.rep:
                continue
            calls_dir = rep / args.calls_dir
            if not calls_dir.is_dir():
                print(f"skip {cfg}/{rep.name}: no {args.calls_dir}", file=sys.stderr)
                continue
            selected = read_pairs(rep / PAIRS_FILE) if args.pairs in ("selected", "both") else []
            control = read_pairs(rep / CONTROL_FILE) if args.pairs in ("control", "both") else []
            selected_dirs = {(x, y) for x, y in selected} | {(y, x) for x, y in selected}
            control_dirs = {(x, y) for x, y in control} | {(y, x) for x, y in control}
            dirs = sorted(selected_dirs | control_dirs)
            if not dirs:
                continue
            print(f"{cfg}/{rep.name}: truth for {len(dirs)} directions...", flush=True)
            names_by_tip = read_names(rep / "genomes/names.tsv")
            label_dirs = sorted({(names_by_tip[x], names_by_tip[y]) for x, y in dirs})
            labels, chroms, names, coords, species, sp_w = truth.build(rep, label_dirs)

            call_rows, truth_rows = [], []
            for owner, other in dirs:
                pair_type = "target" if (owner, other) in selected_dirs else "control"
                lox, loy = names_by_tip[owner], names_by_tip[other]
                bp = truth.category_bp(labels, chroms, lox, loy)
                query_len = sum(chroms.get(lox, {}).values())
                su = species.dist(lox, loy, sp_w)
                truth_rows.append([rep.name, owner, other, pair_type, str(query_len),
                                   "NA" if su is None else f"{su:.6g}",
                                   *(str(bp[c]) for c in CATS)])
                path = calls_dir / f"{owner}__{other}.tsv"
                if not path.is_file():
                    continue
                per_seq = labels.get((lox, loy), {})
                skipped_whole = skipped_missing_d = skipped_unplaced = 0
                for row in read_calls(path):
                    if row.get("threshold") == "NA":
                        skipped_whole += 1
                        continue
                    if row.get("d") == "NA":
                        skipped_missing_d += 1
                        continue
                    score = num(row.get(args.score_col))
                    if not math.isfinite(score):
                        skipped_missing_d += 1
                        continue
                    seqid = row["seq"]
                    start, end = int(row["start"]), int(row["end"])
                    acc = truth.annotate_call(per_seq, seqid, start, end)
                    if acc is None:
                        skipped_unplaced += 1
                        continue
                    top = max(CATS, key=lambda c: (acc[c], -CATS.index(c)))
                    call_rows.append([
                        rep.name, owner, other, pair_type, seqid, str(start), str(end),
                        str(end - start + 1), row["side"], f"{score:.6g}", row.get("d", "NA"),
                        *(str(acc[c]) for c in CATS), top])
                if skipped_whole or skipped_missing_d or skipped_unplaced:
                    print(f"  {owner}__{other}: whole={skipped_whole} "
                          f"missing_d={skipped_missing_d} unplaced={skipped_unplaced}", flush=True)

            with open(rep / f"{args.tag}-calls.tsv", "w") as fh:
                fh.write("\t".join(call_header) + "\n")
                for r in call_rows:
                    fh.write("\t".join(r) + "\n")
            with open(rep / f"{args.tag}-pair-truth.tsv", "w") as fh:
                fh.write("\t".join(truth_header) + "\n")
                for r in truth_rows:
                    fh.write("\t".join(r) + "\n")
            combined_calls.extend(call_rows)
            combined_truth.extend(truth_rows)
            print(f"{cfg}/{rep.name}: {len(call_rows)} calls, {len(truth_rows)} pairs", flush=True)

        if combined_calls or combined_truth:
            with open(rep_root / f"{args.tag}-calls.tsv", "w") as fh:
                fh.write("\t".join(call_header) + "\n")
                for r in combined_calls:
                    fh.write("\t".join(r) + "\n")
            with open(rep_root / f"{args.tag}-pair-truth.tsv", "w") as fh:
                fh.write("\t".join(truth_header) + "\n")
                for r in combined_truth:
                    fh.write("\t".join(r) + "\n")
            print(f"{cfg}: {len(combined_calls)} calls, {len(combined_truth)} pairs -> "
                  f"{rep_root / f'{args.tag}-calls.tsv'}", flush=True)


if __name__ == "__main__":
    main()
