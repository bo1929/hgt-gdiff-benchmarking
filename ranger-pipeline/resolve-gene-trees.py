#!/usr/bin/env python3
"""Resolve weakly supported gene-tree edges with native RANGER OptResolutions.

Mode:
    true-st   use species/species_complete.nwk

Outputs per replicate:
    results/ranger-optresolutions__true-st__iqtree-gtrg-ufboot1000/
        resolutions/fam<F>.txt
        logs/fam<F>.log
        summary.tsv
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import json
import os
import re
import signal
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GENE_CONFIG = "ranger-gene-trees__iqtree-gtrg-ufboot1000"
OUT_DIR = "results/ranger-optresolutions__true-st__iqtree-gtrg-ufboot1000"
OPTRES = ROOT / "archive/2026-12-07-cleanup/diagnostics/top-level/ranger-test/official/Linux/SupplementaryPrograms/OptResolutions.linux"
SUPPORT = re.compile(r"\)[0-9.]+(?=[:),;])")


def read_tree_status(rep: Path) -> set[str]:
    path = rep / "results" / GENE_CONFIG / "tree-status.tsv"
    if not path.is_file():
        return set()
    return {r["family"] for r in csv.DictReader(open(path), delimiter="\t")
            if r["status"] == "included"}


def parse_resolutions(text: str, original: str) -> list[str]:
    lines = text.splitlines()
    trees = []
    started = False
    for line in lines:
        if line.startswith("---------------- Optimal resolutions"):
            started = True
            continue
        if started:
            line = line.strip()
            if line.startswith("("):
                trees.append(line)
            elif trees:
                break
    if not trees:
        trees = [SUPPORT.sub(")", original.strip())]
    return trees


def elapsed_from_log(log_path: Path) -> str:
    if not log_path.is_file():
        return ""
    text = log_path.read_text()
    m = re.findall(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*([0-9:.]+)", text)
    return m[-1] if m else ""


def run_one(rep: Path, tree_path: Path, species: str, dest: Path, log_dir: Path,
            keep: int, boot: int, timeout: float, previous: dict[str, dict],
            cost: tuple[int, int, int] = (2, 3, 1)):
    family = tree_path.stem
    out_path = dest / f"{family}.txt"
    log_path = log_dir / f"{family}.log"
    if out_path.is_file() and out_path.stat().st_size:
        trees = sum(1 for line in out_path.read_text().splitlines() if line.strip())
        return {"family": family, "status": "ok", "elapsed_s": elapsed_from_log(log_path),
                "trees": trees, "returncode": 0, "log": str(log_path)}
    old = previous.get(family)
    if old and old.get("status") in ("timeout", "failed"):
        return old
    original = tree_path.read_text().strip()
    with tempfile.TemporaryDirectory() as tmp:
        inp = Path(tmp) / f"{family}.in"
        outp = Path(tmp) / f"{family}.out"
        inp.write_text(species + "\n" + original + "\n")
        cmd = ["/usr/bin/time", "-v", "-o", str(log_path),
               str(OPTRES), "-i", str(inp), "-o", str(outp),
               "-D", str(cost[0]), "-T", str(cost[1]), "-L", str(cost[2]),
               "-B", str(boot), "-N", str(keep)]
        proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                                start_new_session=True)
        try:
            proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait()
            return {"family": family, "status": "timeout", "elapsed_s": "",
                    "trees": "", "returncode": "", "log": str(log_path)}
        if proc.returncode != 0 or not outp.is_file():
            return {"family": family, "status": "failed", "elapsed_s": "",
                    "trees": "", "returncode": proc.returncode, "log": str(log_path)}
        trees = parse_resolutions(outp.read_text(), original)
    out_path.write_text("\n".join(trees) + "\n")
    elapsed = elapsed_from_log(log_path)
    return {"family": family, "status": "ok", "elapsed_s": elapsed,
            "trees": len(trees), "returncode": proc.returncode, "log": str(log_path)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=("true-st", "estimated-st"), default="true-st")
    ap.add_argument("--condition", default=None)
    ap.add_argument("--rep", default=None)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--only", default="", help="comma-separated family numbers")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--boot", type=int, default=80)
    ap.add_argument("--keep", type=int, default=10)
    ap.add_argument("--timeout", type=float, default=120.0)
    ap.add_argument("--D", type=int, default=2, help="duplication cost")
    ap.add_argument("--T", type=int, default=3, help="transfer cost")
    ap.add_argument("--L", type=int, default=1, help="loss cost")
    ap.add_argument("--out-root", default=None,
                    help="optional root dir: <out-root>/<condition>/<rep>/resolutions|logs|summary.tsv")
    args = ap.parse_args()
    if args.mode != "true-st":
        raise SystemExit("estimated-st is not implemented yet")

    root = ROOT / "replicates"
    if args.condition:
        reps = sorted(p for p in (root / args.condition).glob("*") if p.is_dir())
    else:
        reps = sorted(p for p in root.glob("*/*") if p.is_dir())
    if args.rep:
        reps = [p for p in reps if p.name == args.rep]
    wanted = {int(x) for x in args.only.split(",") if x.strip()}

    for rep in reps:
        species_path = rep / "species/species_complete.nwk"
        if not species_path.is_file():
            raise SystemExit(f"missing species tree: {species_path}")
        species = species_path.read_text().strip()
        out = Path(args.out_root) / rep.parent.name / rep.name if args.out_root else rep / OUT_DIR
        dest, log_dir = out / "resolutions", out / "logs"
        dest.mkdir(parents=True, exist_ok=True)
        log_dir.mkdir(parents=True, exist_ok=True)
        included = read_tree_status(rep)
        trees = sorted((rep / "results" / GENE_CONFIG / "trees").glob("fam*.nwk"))
        trees = [p for p in trees
                 if (not included or p.stem in included)
                 and (not wanted or int(p.stem[3:]) in wanted)]
        if args.limit:
            trees = trees[:args.limit]
        print(f"{rep.parent.name}/{rep.name}: {len(trees)} families", flush=True)
        previous = {}
        prev_path = out / "summary.tsv"
        if prev_path.is_file():
            previous = {r["family"]: r for r in csv.DictReader(open(prev_path), delimiter="\t")}
        rows = []
        with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = [pool.submit(run_one, rep, t, species, dest, log_dir,
                                args.keep, args.boot, args.timeout, previous,
                                (args.D, args.T, args.L)) for t in trees]
            for fut in cf.as_completed(futs):
                rows.append(fut.result())
        rows.sort(key=lambda r: int(r["family"][3:]))
        with open(out / "summary.tsv", "w", newline="") as fh:
            fields = ["family", "status", "elapsed_s", "trees", "returncode", "log"]
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            w.writeheader(); w.writerows(rows)
        print(f"{rep.parent.name}/{rep.name}: done", flush=True)


if __name__ == "__main__":
    main()
