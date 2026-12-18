#!/usr/bin/env python3
"""Run gdiff v0.10 detect on selected and/or control pairs.

Input layout:
    replicates/<condition>/<rep>/selected_pairs.tsv
    replicates/<condition>/<rep>/control_pairs.tsv

Outputs:
    replicates/<condition>/<rep>/results/gdiff-detect__k25-w25-h10-frac100/<query>__<reference>.tsv
    replicates/<condition>/<rep>/results/gdiff-detect__k25-w25-h10-frac100/logs/<query>__<reference>.log

Pair tables are directional; each row is run as written.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPLICATES = ROOT / "replicates"
GDIFF = ROOT / "bin" / "gdiff-detect"

PAIRS_FILE = "selected_pairs.tsv"
CONTROL_FILE = "control_pairs.tsv"
SKETCH_DIR = "gdiff-sketch__k25-w25-h10-frac100"
PARAMS_FILE = "params.json"

SKETCH_K = 25
SKETCH_W = 25
SKETCH_H = 10
SKETCH_L = 0
SKETCH_FRAC = 1.0
SKETCH_SAMPLE_SIZE = 1000
SKETCH_CANONICAL = True
SKETCH_SEED = 0

WINDOW = 500
BIN_SHIFT = 3
HDIST_TH = 3
SAMPLE_SIZE = 1000
TAIL_PROB = 1.0
PROBES = 16
SEED = 0
THREADS = 1
WORKERS = 4


def binary_info() -> dict:
    out = subprocess.run([str(GDIFF), "--version"], capture_output=True, text=True)
    version = (out.stdout or out.stderr).strip().splitlines()[0] if (out.stdout or out.stderr) else "?"
    h = hashlib.sha256()
    with open(GDIFF, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return {"path": str(GDIFF), "version": version, "sha256": h.hexdigest()}


def signature(p: dict) -> dict:
    return {
        "sketch": {
            "k": SKETCH_K, "w": SKETCH_W, "h": SKETCH_H, "l": SKETCH_L,
            "frac": SKETCH_FRAC, "sample_size": SKETCH_SAMPLE_SIZE,
            "canonical": SKETCH_CANONICAL, "seed": SKETCH_SEED,
            "dir": SKETCH_DIR,
        },
        "detect": dict(p),
        "binary": binary_info(),
    }


def read_pairs(path: Path) -> list[tuple[str, str]]:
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


TIME_BIN = "/usr/bin/time"


def run(cmd: list[str], log: Path, tag: str) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "w") as err:
        proc = subprocess.run([TIME_BIN, "-v", *cmd], stdout=subprocess.DEVNULL, stderr=err, text=True)
    if proc.returncode != 0:
        tail = "\n".join(log.read_text().strip().splitlines()[-6:])
        raise RuntimeError(f"{tag} failed ({proc.returncode})\n{tail}")


def sketch_cmd(fasta: Path, out: Path) -> list[str]:
    cmd = [str(GDIFF), "--seed", str(SKETCH_SEED), "sketch", "-i", str(fasta),
           "-o", str(out), "-k", str(SKETCH_K), "-w", str(SKETCH_W),
           "-h", str(SKETCH_H), "--frac", str(SKETCH_FRAC),
           "-l", str(SKETCH_L), "--sample-size", str(SKETCH_SAMPLE_SIZE),
           "--canonical" if SKETCH_CANONICAL else "--no-canonical", "--no-keep-seq"]
    return cmd


def detect_cmd(fasta: Path, sketch: Path, out: Path, p: dict) -> list[str]:
    cmd = [str(GDIFF), "--seed", str(p["seed"]), "detect", str(fasta), str(sketch),
           "-t", str(p["threads"]), "-l", str(p["window"]), "-b", str(p["bin_shift"]),
           "--hdist-th", str(p["hdist_th"]), "--sample-size", str(p["sample_size"]),
           "--chisq", str(p["chisq"]), "--tail-prob", str(p["tail_prob"]), "-o", str(out)]
    if p["thresholds"]:
        cmd += ["--thresholds", *[str(x) for x in p["thresholds"]]]
    else:
        cmd += ["--probes", str(p["probes"])]
    return cmd


def clear_if_stale(rep: Path, ddir: Path, ldir: Path, current: dict) -> None:
    path = ddir / PARAMS_FILE
    stale = False
    if path.is_file():
        try:
            stale = json.loads(path.read_text()) != current
        except json.JSONDecodeError:
            stale = True
    elif any(ddir.glob("*.tsv")):
        stale = True
    if stale:
        n_tsv = len(list(ddir.glob("*.tsv")))
        for f in ddir.glob("*.tsv"):
            f.unlink()
        for f in ldir.glob("*.log"):
            f.unlink()
        print(f"{rep.parent.name}/{rep.name}: parameters changed — cleared {n_tsv} detect outputs", flush=True)
    path.write_text(json.dumps(current, indent=1, sort_keys=True) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", default=None, help="restrict to one design condition")
    ap.add_argument("--rep", default=None, help="restrict to one replicate id")
    ap.add_argument("--pairs", choices=("selected", "control", "both", "all"), default="selected",
                    help="all = every ordered pair of genomes in the replicate")
    ap.add_argument("--workers", type=int, default=WORKERS)
    ap.add_argument("--threads", type=int, default=THREADS, help="gdiff internal threads per job")
    ap.add_argument("--replicates-root", default=str(REPLICATES))
    ap.add_argument("--genomes", type=int, default=None, help="restrict to replicates with this many genomes")
    ap.add_argument("--window", type=int, default=WINDOW)
    ap.add_argument("--bin-shift", type=int, default=BIN_SHIFT)
    ap.add_argument("--hdist-th", type=int, default=HDIST_TH)
    ap.add_argument("--sample-size", type=int, default=SAMPLE_SIZE)
    ap.add_argument("--chisq", type=float, default=33.00051)
    ap.add_argument("--tail-prob", type=float, default=TAIL_PROB)
    ap.add_argument("--probes", type=int, default=PROBES)
    ap.add_argument("--thresholds", type=float, nargs="+", default=None,
                    help="explicit distance thresholds; disables automatic probes")
    ap.add_argument("--detect-dir", default=None,
                    help="default: results/<gdiff-detect> matching --sketch-dir")
    ap.add_argument("--log-dir", default=None,
                    help="default: <detect-dir>/logs")
    ap.add_argument("--sketch-dir", default=SKETCH_DIR)
    ap.add_argument("--force", action="store_true", help="rerun existing outputs")
    args = ap.parse_args()

    if args.detect_dir is None:
        suffix = args.sketch_dir
        if suffix.startswith("gdiff-sketch__"):
            suffix = suffix[len("gdiff-sketch__"):]
        tag = "thresholds" if args.thresholds else f"probes{args.probes}"
        args.detect_dir = f"results/gdiff-detect__{suffix}-{tag}"
    if args.log_dir is None:
        args.log_dir = f"{args.detect_dir}/logs"

    if not GDIFF.is_file():
        raise SystemExit(f"error: no gdiff-detect at {GDIFF}")
    if not os.access(GDIFF, os.X_OK):
        GDIFF.chmod(0o755)

    p = {
        "window": args.window, "bin_shift": args.bin_shift, "hdist_th": args.hdist_th,
        "sample_size": args.sample_size, "chisq": args.chisq, "tail_prob": args.tail_prob,
        "probes": args.probes, "thresholds": args.thresholds, "seed": SEED,
        "threads": args.threads, "core": True, "independent_levels": True,
    }

    reps_root = Path(args.replicates_root)
    if args.condition:
        reps = sorted(pth for pth in (reps_root / args.condition).glob("*") if pth.is_dir())
    else:
        reps = sorted(pth for pth in reps_root.glob("*/*") if pth.is_dir())
    if args.rep:
        reps = [pth for pth in reps if pth.name == args.rep]
    reps = [pth for pth in reps
            if (args.pairs == "all"
                or (args.pairs in ("selected", "both") and (pth / PAIRS_FILE).is_file())
                or (args.pairs in ("control", "both") and (pth / CONTROL_FILE).is_file()))]
    if args.genomes is not None:
        kept = []
        for pth in reps:
            nf = pth / "genomes/names.tsv"
            if nf.is_file() and sum(1 for _ in open(nf)) - 1 == args.genomes:
                kept.append(pth)
        reps = kept
    if not reps:
        raise SystemExit(f"error: no replicates with requested pair tables under {reps_root}")

    current = signature(p)
    print(f"gdiff-detect {current['binary']['version']} "
          f"sha256={current['binary']['sha256'][:12]} probes={p['probes']} "
          f"window={p['window']} bin_shift={p['bin_shift']}", flush=True)

    total_ok = total_reuse = total_fail = 0
    for rep in reps:
        names = read_names(rep / "genomes/names.tsv")
        seq = rep / "sequences/genomes"
        pair_list: list[tuple[str, str]] = []
        if args.pairs == "all":
            pair_list = [(x, y) for x in sorted(names) for y in sorted(names) if x != y]
        else:
            if args.pairs in ("selected", "both") and (rep / PAIRS_FILE).is_file():
                pair_list += read_pairs(rep / PAIRS_FILE)
            if args.pairs in ("control", "both") and (rep / CONTROL_FILE).is_file():
                pair_list += read_pairs(rep / CONTROL_FILE)
        dirs = []
        seen = set()
        for x, y in pair_list:
            if (x, y) not in seen:
                seen.add((x, y))
                dirs.append((x, y))
        tips = {t for pair in dirs for t in pair}
        missing = [t for t in tips if t not in names]
        if missing:
            raise SystemExit(f"error: {rep.parent.name}/{rep.name}: tips not in names.tsv: {missing[:3]}")
        fasta = {t: seq / f"genome_{names[t]}.fasta" for t in tips}
        gone = [t for t, path in fasta.items() if not path.is_file()]
        if gone:
            raise SystemExit(f"error: {rep.parent.name}/{rep.name}: no FASTA for {gone[:3]}")

        sdir = rep / args.sketch_dir
        ddir = rep / args.detect_dir
        ldir = rep / args.log_dir
        sdir.mkdir(parents=True, exist_ok=True)
        ddir.mkdir(parents=True, exist_ok=True)
        ldir.mkdir(parents=True, exist_ok=True)
        clear_if_stale(rep, ddir, ldir, current)

        todo_sketch = [(t, fasta[t], sdir / f"{t}.skc") for t in sorted(tips)
                       if not ((sdir / f"{t}.skc").is_file()
                               and (sdir / f"{t}.skc").stat().st_size)]
        if todo_sketch:
            print(f"{rep.parent.name}/{rep.name}: sketching {len(todo_sketch)} refs", flush=True)
            failures = []
            with ThreadPoolExecutor(max_workers=min(args.workers, len(todo_sketch))) as pool:
                futs = {pool.submit(run, sketch_cmd(f, o), ldir / f"sketch-{t}.log",
                                    f"sketch {t}"): t
                        for t, f, o in todo_sketch}
                for fut in as_completed(futs):
                    try:
                        fut.result()
                    except RuntimeError as exc:
                        failures.append(str(exc))
            if failures:
                for f in failures[:5]:
                    print(f"  {f}", file=sys.stderr)
                raise SystemExit(1)

        todo, reuse = [], 0
        for q, r in dirs:
            out = ddir / f"{q}__{r}.tsv"
            if not args.force and out.is_file() and out.stat().st_size:
                reuse += 1
            else:
                todo.append((q, r, fasta[q], sdir / f"{r}.skc", out))

        print(f"{rep.parent.name}/{rep.name}: {len(dirs)} directions, "
              f"{reuse} reused, {len(todo)} to run", flush=True)
        failures = []
        done = 0
        started = time.time()
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = {}
            for q, r, qf, skc, out in todo:
                tmp = out.with_name(out.name + ".tmp")
                log = ldir / f"{q}__{r}.log"
                futs[pool.submit(run, detect_cmd(qf, skc, tmp, p), log,
                                 f"detect {q} vs {r}")] = (out, tmp, log)
            for fut in as_completed(futs):
                out, tmp, log = futs[fut]
                try:
                    fut.result()
                    tmp.replace(out)
                    done += 1
                    if done % 100 == 0:
                        print(f"  {done}/{len(todo)} ({time.time() - started:.0f}s)", flush=True)
                except RuntimeError as exc:
                    tmp.unlink(missing_ok=True)
                    failures.append(str(exc))
        total_ok += done
        total_reuse += reuse
        total_fail += len(failures)
        print(f"{rep.parent.name}/{rep.name}: {done} written, {reuse} reused, "
              f"{len(failures)} failed ({time.time() - started:.0f}s)", flush=True)
        if failures:
            for f in failures[:10]:
                print(f"  {f}", file=sys.stderr)

    print(f"done: {total_ok} written, {total_reuse} reused, {total_fail} failed", flush=True)
    if total_fail:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
