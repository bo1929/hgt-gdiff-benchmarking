#!/usr/bin/env python3
"""Select target/control directions for one HGT v2 replicate.

Truth-only selection from genes_per_pair.tsv:
  target  = pairs with T_total > 0, ranked by T_total (T + Tx) descending;
            take the top --cap/2 pairs
  control = pairs with T_total == 0 and S > 0; sampled across d_clock
            quantiles and disjoint from targets

T_total is T + Tx today; the name leaves room to add Sx later.  There is no
minimum-T threshold: the target set is simply the strongest T_total pairs,
capped at --cap directions.

Both directions of each selected pair are written.  Small trees (<= 8
genomes) use --small-cap directions per class.

    python3 select-pairs.py --run-dir runs/n16 --cap 32
"""
from __future__ import annotations

import argparse
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import parse_newick, patristic_distances

DEFAULT_CAP = 32
SMALL_CAP = 12


def read_counts(path: Path) -> list[dict]:
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ix, iy = header.index("x"), header.index("y")
        iT, iTx = header.index("T"), header.index("Tx")
        iS = header.index("S")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= max(ix, iy, iT, iTx, iS):
                continue
            rows.append({"x": f[ix], "y": f[iy], "T": int(f[iT]),
                         "Tx": int(f[iTx]), "S": int(f[iS])})
    return rows


def load_dclock(run_dir: Path) -> dict[tuple[str, str], float]:
    path = run_dir / "sequences" / "clock_species_tree_extant.nwk"
    if not path.is_file():
        print(f"warning: no {path}; d_clock unavailable", file=sys.stderr)
        return {}
    return patristic_distances(parse_newick(path.read_text()))


def qbin(pairs: list[dict], n_bins: int) -> dict[int, list[dict]]:
    pairs = sorted(pairs, key=lambda r: (r["d_clock"], r["x"], r["y"]))
    out = {i: [] for i in range(n_bins)}
    for i, r in enumerate(pairs):
        out[min(n_bins - 1, i * n_bins // max(1, len(pairs)))].append(r)
    return out


def stratified_controls(pairs: list[dict], n_pairs: int, rng: random.Random) -> list[dict]:
    if n_pairs >= len(pairs):
        return list(pairs)
    n_bins = min(4, max(1, len(pairs)))
    bins = qbin(pairs, n_bins)
    chosen: list[dict] = []
    while len(chosen) < n_pairs:
        progressed = False
        for b in range(n_bins):
            if len(chosen) >= n_pairs:
                break
            bucket = [r for r in bins[b] if r not in chosen]
            if bucket:
                chosen.append(rng.choice(bucket))
                progressed = True
        if not progressed:
            break
    return chosen


def both_directions(rows: list[dict]) -> list[dict]:
    out = []
    for r in rows:
        out.append({"x": r["x"], "y": r["y"]})
        out.append({"x": r["y"], "y": r["x"]})
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run-dir", required=True, type=Path)
    ap.add_argument("--cap", type=int, default=DEFAULT_CAP,
                    help="max directions per class (target and control)")
    ap.add_argument("--small-cap", type=int, default=SMALL_CAP,
                    help="cap for <=8-genome runs")
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()

    run = args.run_dir
    counts_path = run / "genes_per_pair.tsv"
    if not counts_path.is_file():
        raise SystemExit(f"missing {counts_path}")
    rows = read_counts(counts_path)
    if not rows:
        raise SystemExit(f"no pairs in {counts_path}")

    names_path = run / "genomes" / "names.tsv"
    n_extant = sum(1 for _ in open(names_path)) - 1 if names_path.is_file() else 0
    cap = args.small_cap if 0 < n_extant <= 8 else args.cap

    dclk = load_dclock(run)
    for r in rows:
        r["d_clock"] = dclk.get((r["x"], r["y"]), dclk.get((r["y"], r["x"]), float("nan")))
        r["T_total"] = r["T"] + r["Tx"]

    # strongest targets first; tie-break by d_clock and names
    targets = sorted((r for r in rows if r["T_total"] > 0),
                     key=lambda r: (-r["T_total"], r["d_clock"], r["x"], r["y"]))
    target_pairs = min(len(targets), cap // 2)
    chosen_targets = targets[:target_pairs]

    target_keys = {tuple(sorted((r["x"], r["y"]))) for r in chosen_targets}
    controls = [r for r in rows
                if r["T_total"] == 0 and r["S"] > 0
                and tuple(sorted((r["x"], r["y"]))) not in target_keys]
    control_pairs = min(len(controls), cap // 2)
    chosen_controls = stratified_controls(controls, control_pairs, random.Random(args.seed))

    tdirs = both_directions(chosen_targets)[:cap]
    cdirs = both_directions(chosen_controls)[:cap]

    with open(run / "selected_pairs.tsv", "w") as fh:
        fh.write("x\ty\tT\tTx\tT_total\tS\td_clock\n")
        for r in tdirs:
            src = next(s for s in chosen_targets
                       if (s["x"], s["y"]) == (r["x"], r["y"]) or (s["y"], s["x"]) == (r["x"], r["y"]))
            fh.write(f"{r['x']}\t{r['y']}\t{src['T']}\t{src['Tx']}\t{src['T_total']}\t{src['S']}\t{src['d_clock']:.6g}\n")
    with open(run / "control_pairs.tsv", "w") as fh:
        fh.write("x\ty\tS\td_clock\n")
        for r in cdirs:
            src = next(s for s in chosen_controls
                       if (s["x"], s["y"]) == (r["x"], r["y"]) or (s["y"], s["x"]) == (r["x"], r["y"]))
            fh.write(f"{r['x']}\t{r['y']}\t{src['S']}\t{src['d_clock']:.6g}\n")

    with open(run / "selection_summary.tsv", "w") as fh:
        fh.write("n_extant\tn_pairs\tcap\tn_target_pairs\tn_target_dirs\t"
                 "n_control_pairs\tn_control_dirs\n")
        fh.write(f"{n_extant}\t{len(rows)}\t{cap}\t{len(chosen_targets)}\t{len(tdirs)}\t"
                 f"{len(chosen_controls)}\t{len(cdirs)}\n")
    print(f"{run}: n={n_extant} targets={len(chosen_targets)} pairs/{len(tdirs)} dirs, "
          f"controls={len(chosen_controls)} pairs/{len(cdirs)} dirs (cap {cap}, top T_total)")


if __name__ == "__main__":
    main()
