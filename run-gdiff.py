#!/usr/bin/env python3
"""Sketch and map the selected pairs of every replicate with gdiff.

    replicates/<CONFIG>/<NN>/gdiff-sketches/<tip>.skc
    replicates/<CONFIG>/<NN>/gdiff-map-results/<query>__<reference>.tsv

One sketch per genome appearing in selected_pairs-top_p.tsv, shared by every map
of that replicate. Existing sketches and map outputs are reused, so a rerun
resumes; changing any parameter clears that replicate's sketches and maps first,
since both would otherwise be stale.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPLICATES = ROOT / "replicates"
GDIFF = ROOT / "bin" / "gdiff"

PAIRS_FILE = "selected_pairs-top_p.tsv"
SKETCH_DIR = "gdiff-sketches"
MAP_DIR = "gdiff-map-results"
PARAMS_FILE = "params.json"

# ---- sketch parameters
SKETCH_K = 25
SKETCH_W = None # Default -> k
SKETCH_H = None # Default -> max(k//2 - 2, k - 16)
SKETCH_FRAC = 0.5
SKETCH_CANONICAL = True
SKETCH_L = 0 # window length in k-mers; 0 = buckets only
SKETCH_SAMPLE_SIZE = 1000
SKETCH_IGNORE_SPURIOUS = False
SKETCH_KEEP_SEQ = False
SKETCH_SEED = 0

# ---- map parameters
WINDOW = 500
HDIST_TH = 3
MAP_SAMPLE_SIZE = 500
LEVELS = ("0.01", "0.001", "0.0001")
BIN_SHIFT = 0
INDEPENDENT_LEVELS = False

BOTH_DIRECTIONS = True
WORKERS = 24


def effective_sketch() -> dict:
    w = SKETCH_W if SKETCH_W is not None else SKETCH_K
    h = SKETCH_H if SKETCH_H is not None else max(SKETCH_K // 2 - 2, SKETCH_K - 16)
    return {"k": SKETCH_K, "w": w, "h": h, "frac": SKETCH_FRAC,
            "canonical": SKETCH_CANONICAL, "l": SKETCH_L,
            "sample_size": SKETCH_SAMPLE_SIZE, "keep_seq": SKETCH_KEEP_SEQ,
            "ignore_spurious": SKETCH_IGNORE_SPURIOUS, "seed": SKETCH_SEED}


def signature() -> dict:
    return {"sketch": effective_sketch(),
            "map": {"window": WINDOW, "hdist_th": HDIST_TH,
                    "sample_size": MAP_SAMPLE_SIZE, "levels": list(LEVELS),
                    "bin_shift": BIN_SHIFT,
                    "independent_levels": INDEPENDENT_LEVELS}}


def sketch_cmd(fasta: Path, out: Path) -> list[str]:
    e = effective_sketch()
    cmd = [str(GDIFF), "--seed", str(SKETCH_SEED), "sketch", "-i", str(fasta), "-o", str(out),
           "-k", str(e["k"]), "-l", str(e["l"]), "--frac", str(e["frac"]),
           "--sample-size", str(e["sample_size"]),
           "--canonical" if e["canonical"] else "--no-canonical",
           "--keep-seq" if e["keep_seq"] else "--no-keep-seq"]
    if SKETCH_W is not None:
        cmd += ["-w", str(SKETCH_W)]
    if SKETCH_H is not None:
        cmd += ["-h", str(SKETCH_H)]
    if e["ignore_spurious"]:
        cmd.append("--ignore-spurious")
    return cmd


def read_pairs(path: Path) -> list[tuple[str, str]]:
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_x, i_y = header.index("x"), header.index("y")
        return [(f[i_x], f[i_y])
                for f in (line.rstrip("\n").split("\t") for line in fh if line.strip())]


def read_names(path: Path) -> dict[str, str]:
    names: dict[str, str] = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_node, i_name = header.index("node"), header.index("name")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(i_node, i_name):
                names[f[i_name]] = f[i_node]
    return names


def run(cmd: list[str], tag: str) -> None:
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        tail = "\n".join((proc.stderr or proc.stdout).strip().splitlines()[-6:])
        raise RuntimeError(f"{tag} failed ({proc.returncode})\n{tail}")


def clear_if_stale(rep: Path, sdir: Path, mdir: Path) -> None:
    path = sdir / PARAMS_FILE
    current = signature()
    stale = False
    if path.is_file():
        try:
            stale = json.loads(path.read_text()) != current
        except json.JSONDecodeError:
            stale = True
    elif any(sdir.glob("*.skc")):
        stale = True
    if stale:
        n_skc = len(list(sdir.glob("*.skc")))
        n_map = len(list(mdir.glob("*.tsv")))
        for f in sdir.glob("*.skc"):
            f.unlink()
        for f in mdir.glob("*.tsv"):
            f.unlink()
        print(f"{rep.parent.name}/{rep.name}: parameters changed — cleared "
              f"{n_skc} sketches and {n_map} maps", flush=True)
    path.write_text(json.dumps(current, indent=1, sort_keys=True) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--base", default=None, help="restrict to one replicate id, e.g. 04")
    ap.add_argument("--workers", type=int, default=WORKERS)
    args = ap.parse_args()

    if not GDIFF.is_file():
        raise SystemExit(f"error: no gdiff at {GDIFF}")
    if not os.access(GDIFF, os.X_OK):
        GDIFF.chmod(0o755)

    pattern = f"{args.config}/*" if args.config else "*/*"
    reps = sorted(p for p in REPLICATES.glob(pattern) if (p / PAIRS_FILE).is_file())
    if args.base:
        reps = [p for p in reps if p.name == args.base]
    if not reps:
        raise SystemExit(f"error: no replicates with {PAIRS_FILE} under {REPLICATES}")

    sketch_jobs: list[tuple[Path, str, Path, Path]] = []
    map_jobs: list[tuple[Path, str, Path, str, Path, Path]] = []

    for rep in reps:
        names = read_names(rep / "genomes/names.tsv")
        seq = rep / "sequences/genomes"
        pairs = read_pairs(rep / PAIRS_FILE)
        tips = {t for pair in pairs for t in pair}
        missing = [t for t in tips if t not in names]
        if missing:
            raise SystemExit(f"error: {rep.name}: tips not in names.tsv: {missing[:3]}")
        fasta = {t: seq / f"genome_{names[t]}.fasta" for t in tips}
        gone = [t for t, p in fasta.items() if not p.is_file()]
        if gone:
            raise SystemExit(f"error: {rep.name}: no FASTA for {gone[:3]}")

        sdir = rep / SKETCH_DIR
        mdir = rep / MAP_DIR
        sdir.mkdir(exist_ok=True)
        mdir.mkdir(exist_ok=True)
        clear_if_stale(rep, sdir, mdir)

        for tip in sorted(tips):
            sketch_jobs.append((rep, tip, fasta[tip], sdir / f"{tip}.skc"))
        for x, y in pairs:
            for q, r in ([(x, y), (y, x)] if BOTH_DIRECTIONS else [(x, y)]):
                map_jobs.append((rep, q, fasta[q], r, sdir / f"{r}.skc",
                                 mdir / f"{q}__{r}.tsv"))

    todo_sketch = [j for j in sketch_jobs if not (j[3].is_file() and j[3].stat().st_size)]
    failures: list[str] = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(run, sketch_cmd(j[2], j[3]), f"sketch {j[1]}"): j
                   for j in todo_sketch}
        for fut in as_completed(futures):
            try:
                fut.result()
            except RuntimeError as exc:
                failures.append(str(exc))
    print(f"sketches: {len(sketch_jobs) - len(todo_sketch)} reused, "
          f"{len(todo_sketch) - len(failures)} built, {len(failures)} failed", flush=True)
    if failures:
        for f in failures:
            print(f"  {f}", file=sys.stderr)
        raise SystemExit(1)

    todo_map = [j for j in map_jobs if not (j[5].is_file() and j[5].stat().st_size)]
    failures = []
    done = 0
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {}
        for rep, q, qfasta, r, skc, out in todo_map:
            tmp = out.with_name(out.name + ".tmp")
            cmd = [str(GDIFF), "map", str(qfasta), str(skc),
                   "-l", str(WINDOW), "--hdist-th", str(HDIST_TH),
                   "--sample-size", str(MAP_SAMPLE_SIZE), "--levels", *LEVELS,
                   "-b", str(BIN_SHIFT), "-o", str(tmp)]
            if INDEPENDENT_LEVELS:
                cmd.append("--independent-levels")
            futures[pool.submit(run, cmd, f"map {q} vs {r}")] = (out, tmp)
        for fut in as_completed(futures):
            out, tmp = futures[fut]
            try:
                fut.result()
                tmp.replace(out)
                done += 1
                if done % 100 == 0:
                    print(f"  {done}/{len(todo_map)} maps", flush=True)
            except RuntimeError as exc:
                tmp.unlink(missing_ok=True)
                failures.append(str(exc))

    print(f"maps: {len(map_jobs) - len(todo_map)} reused, {done} written, "
          f"{len(failures)} failed", flush=True)
    if failures:
        for f in failures[:10]:
            print(f"  {f}", file=sys.stderr)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
