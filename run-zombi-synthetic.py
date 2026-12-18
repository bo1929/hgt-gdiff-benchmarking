#!/usr/bin/env python3
"""Generalized all-synthetic Zombi2 replicate for the HGT v2 benchmark.

One tree size / divergence / HGT setting per call. Writes the standard
zombi2 layout under --out-dir and a params.json with the exact commands.

    python3 run-zombi-synthetic-v2.py --out-dir runs/pilot/n16 \
      --seed 7001 --n-extant 16 --divergence 0.10 \
      --transfer 1.0 --transfer-extent 3000
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PROJECT_VENV = ROOT / ".venv/bin/zombi2"
FALLBACK_ZOMBI2 = Path.home() / "micromamba/envs/zombi2/bin/zombi2"
DEFAULT_ZOMBI2 = Path(os.environ.get(
    "ZOMBI2", str(PROJECT_VENV if PROJECT_VENV.is_file() else FALLBACK_ZOMBI2)))


def run(cmd: list[str], log_path: Path) -> None:
    print("+ " + " ".join(str(x) for x in cmd), flush=True)
    proc = subprocess.run([str(x) for x in cmd], capture_output=True, text=True)
    with open(log_path, "a") as fh:
        fh.write("$ " + " ".join(str(x) for x in cmd) + "\n")
        fh.write(proc.stdout)
        fh.write(proc.stderr)
    if proc.returncode != 0:
        sys.stderr.write(f"failed ({proc.returncode}): {cmd}\n")
        sys.stderr.write(proc.stdout[-4000:])
        sys.stderr.write(proc.stderr[-4000:])
        raise SystemExit(1)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--n-extant", type=int, required=True)
    ap.add_argument("--divergence", type=float, required=True)

    ap.add_argument("--root-length", type=int, default=1_000_000)
    ap.add_argument("--gene-length", type=int, default=1000)
    ap.add_argument("--coding-fraction", type=float, default=0.92)
    ap.add_argument("--genes", type=int, default=None,
                    help="override the gene count instead of --coding-fraction")
    ap.add_argument("--chromosomes", type=int, default=1)

    ap.add_argument("--birth", type=float, default=1.0)
    ap.add_argument("--death", type=float, default=0.3)
    ap.add_argument("--duplication", type=float, default=0.5)
    ap.add_argument("--transfer", type=float, default=1.0)
    ap.add_argument("--loss", type=float, default=0.5)
    ap.add_argument("--origination", type=float, default=0.5)
    ap.add_argument("--inversion", type=float, default=0.4)
    ap.add_argument("--transposition", type=float, default=0.0)
    ap.add_argument("--transfer-extent", type=int, default=3000)
    ap.add_argument("--duplication-extent", type=int, default=2000)
    ap.add_argument("--loss-extent", type=int, default=2000)
    ap.add_argument("--inversion-extent", type=int, default=1000)
    ap.add_argument("--transposition-extent", type=int, default=1000)

    ap.add_argument("--model", default="hky85")
    ap.add_argument("--kappa", type=float, default=2.0)
    ap.add_argument("--intergene-model", default="jc69")
    ap.add_argument("--intergene-speed", type=float, default=1.0)
    ap.add_argument("--clock-sigma", type=float, default=0.3)
    ap.add_argument("--gamma-shape", type=float, default=1.0)
    ap.add_argument("--rate-categories", type=int, default=4)
    ap.add_argument("--invariant", type=float, default=0.0)
    ap.add_argument("--parallel", type=int, default=8)
    ap.add_argument("--zombi2", default=os.environ.get("ZOMBI2", str(DEFAULT_ZOMBI2)))
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    if args.genes is None:
        if not 0.0 <= args.coding_fraction <= 1.0:
            raise SystemExit("--coding-fraction must be in [0,1]")
        n_genes = int(args.coding_fraction * args.root_length / args.gene_length)
        n_genes = min(n_genes, args.root_length // args.gene_length)
    else:
        n_genes = args.genes
    if n_genes <= 0:
        raise SystemExit("computed zero genes; adjust --root-length/--coding-fraction")

    out = args.out_dir
    if out.exists() and any(out.iterdir()) and not args.force:
        print(f"{out} exists and is non-empty; use --force to rerun", file=sys.stderr)
        return
    out.mkdir(parents=True, exist_ok=True)
    log = out / "run.log"
    log.write_text("")

    z = args.zombi2
    if not Path(z).is_file():
        raise SystemExit(f"zombi2 not found: {z}")
    ver = subprocess.run([z, "--version"], capture_output=True, text=True)
    m = re.search(r"(\d+)\.(\d+)\.(\d+)", ver.stdout + ver.stderr)
    if not m or tuple(map(int, m.groups())) < (0, 53, 0):
        raise SystemExit(f"zombi2 0.53.0+ required, found: {(ver.stdout + ver.stderr).strip()}")

    species = [
        z, "species", str(out), "--birth", str(args.birth), "--death", str(args.death),
        "--n-extant", str(args.n_extant), "--seed", str(args.seed),
    ]
    genomes = [
        z, "genomes", str(out), "--from", str(out), "--resolution", "nucleotide",
        "--duplication", str(args.duplication), "--transfer", str(args.transfer),
        "--loss", str(args.loss), "--origination", str(args.origination),
        "--transfer-to", "uniform",
        "--transfer-extent", str(args.transfer_extent),
        "--duplication-extent", str(args.duplication_extent),
        "--loss-extent", str(args.loss_extent),
        "--inversion", str(args.inversion),
        "--inversion-extent", str(args.inversion_extent),
        "--transposition", str(args.transposition),
        "--transposition-extent", str(args.transposition_extent),
        "--chromosomes", str(args.chromosomes),
        "--root-length", str(args.root_length), "--genes", str(n_genes),
        "--gene-length", str(args.gene_length),
        "--seed", str(args.seed + 1), "--trim-overlaps",
    ]
    sequences = [
        z, "sequences", str(out), "--model", args.model, "--kappa", str(args.kappa),
        "--intergene-model", args.intergene_model,
        "--intergene-speed", str(args.intergene_speed),
        "--divergence", str(args.divergence),
        "--substitution",
        f"PerSite().varying_among('lineages', LogNormal(0.0, {args.clock_sigma}))",
        "--gamma-shape", str(args.gamma_shape),
        "--rate-categories", str(args.rate_categories),
        "--invariant", str(args.invariant),
        "--seed", str(args.seed + 2), "--parallel", str(args.parallel),
    ]
    fmt = [z, "tools", "format", str(out), "--format", "homology", "markers", "--quiet"]
    if args.force:
        species.append("--force"); genomes.append("--force"); sequences.append("--force")

    params = {
        "args": vars(args) | {"out_dir": str(out), "zombi2": str(z)},
        "n_genes": n_genes,
        "commands": {"species": species, "genomes": genomes,
                     "sequences": sequences, "format": fmt},
    }
    (out / "params.json").write_text(json.dumps(params, indent=1, default=str) + "\n")

    for cmd in (species, genomes, sequences, fmt):
        run(cmd, log)

    fates = out / "species" / "species_fates.tsv"
    extant = []
    if fates.is_file():
        lines = fates.read_text().splitlines()
        for line in lines[1:]:
            f = line.split("\t")
            if len(f) >= 2 and f[1] == "extant":
                extant.append(f[0])
    names = out / "genomes" / "names.tsv"
    names.write_text("node\tname\n" + "".join(f"{x}\t{x}\n" for x in extant))
    print(f"done -> {out}  ({len(extant)} extant genomes)")


if __name__ == "__main__":
    main()
