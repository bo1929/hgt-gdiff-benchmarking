#!/usr/bin/env python3
from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

# ---------------------------------------------------------------- paths -----
ROOT = Path(__file__).resolve().parent
BASE_DIR = ROOT / "base-data"

CONFIG = "slower-intergenic"               # -> replicates/<CONFIG>/NN
OUT_ROOT = ROOT / "replicates" / CONFIG

ZOMBI2 = str(Path.home() / "micromamba/envs/zombi2/bin/zombi2")

# ------------------------------------------------------- event model --------
# Nominal rates, run as-is: no per-clade normalization
TRANSFER = 25.0
DUPLICATION = 8.0
LOSS = 5.0
ORIGINATION = 3.0

TRANSFER_EXTENT = 2000                  # bp, geometric mean
DUPLICATION_EXTENT = 2000
LOSS_EXTENT = 2000

TRANSFER_TO = "uniform"
TRIM_OVERLAPS = True

# ---------------------------------------------------- sequence model --------
MODEL = "hky85"
KAPPA = 2.0                             # hky85 ts/tv
INTERGENE_MODEL = "jc69"                # must be explicit on zombi2 0.52.1
INTERGENE_SPEED = 1.0                   # spacer rate vs gene rate (the axis)
DIVERGENCE = 0.30                       # subs/site, full root-to-tip
CLOCK_SIGMA = 0.1                       # uncorrelated lognormal, lineages
GAMMA_SHAPE = 2.0                       # +G4
RATE_CATEGORIES = 4
INVARIANT = 0.0                         # no +I

# ------------------------------------------------------------ parallel ------
WORKERS = 10                            # bases in flight at once
PARALLEL = 16                           # workers per sequences level

# -------------------------------------------------------- run control -------
SEED = 1                                # genomes SEED+1, sequences SEED+2
OVERWRITE = False                       # False = skip a base that already ran
TOOLS_FORMAT = True                     # zombi2 tools format homology markers


class ZombiError(RuntimeError):
    pass


def newick_tips(text: str) -> list[str]:
    """Tip labels: every label that follows '(' or ',' (none follow ')')."""
    tips, i, n = [], 0, len(text)
    while i < n:
        if text[i] in "(,":
            j = i + 1
            while j < n and text[j] not in ":,();":
                j += 1
            label = text[i + 1:j].strip().strip("'\"")
            if label:
                tips.append(label)
            i = j
        else:
            i += 1
    return tips


def run(cmd: list[str], tag: str) -> None:
    print(f"[{tag}] + " + " ".join(cmd), flush=True)
    if subprocess.run(cmd).returncode != 0:
        raise ZombiError(f"{cmd[1]} failed ({tag})")


def run_base(fasta: Path) -> str:
    """Full zombi run for one base. Returns 'ok' or 'skipped'."""
    nn = fasta.stem
    nwk = fasta.with_suffix(".nwk")
    gff = fasta.with_suffix(".gff3")
    for p in (nwk, gff):
        if not p.is_file():
            raise ZombiError(f"{nn}: missing {p.name}")

    out = OUT_ROOT / nn
    if out.exists() and any(out.iterdir()):
        if not OVERWRITE:
            print(f"[{nn}] done, skipping -> {out}", flush=True)
            return "skipped"
        shutil.rmtree(out)

    tips = newick_tips(nwk.read_text())
    if not tips:
        raise ZombiError(f"{nn}: no tips parsed from {nwk.name}")
    out.mkdir(parents=True, exist_ok=True)

    eff = lambda r: f"{r:g}"  # noqa: E731  (no normalization)
    with tempfile.TemporaryDirectory() as tmp:
        # non-ultrametric input trees make --tip-fates mandatory
        fates = Path(tmp) / "tip_fates.tsv"
        fates.write_text("".join(f"{t}\textant\n" for t in tips))

        cmd = [
            ZOMBI2, "genomes", str(out),
            "--from", str(nwk), "--tip-fates", str(fates),
            "--resolution", "nucleotide",
            "--gff", str(gff), "--fasta", str(fasta),
            "--duplication", eff(DUPLICATION),
            "--transfer", eff(TRANSFER),
            "--loss", eff(LOSS),
            "--origination", eff(ORIGINATION),
            "--transfer-to", TRANSFER_TO,
            "--transfer-extent", str(TRANSFER_EXTENT),
            "--duplication-extent", str(DUPLICATION_EXTENT),
            "--loss-extent", str(LOSS_EXTENT),
            "--seed", str(SEED + 1),
        ]
        if TRIM_OVERLAPS:
            cmd.append("--trim-overlaps")
        run(cmd, nn)

    run([
        ZOMBI2, "sequences", str(out),
        "--model", MODEL,
        "--kappa", f"{KAPPA:g}",
        "--intergene-model", INTERGENE_MODEL,
        "--intergene-speed", f"{INTERGENE_SPEED:g}",
        "--divergence", f"{DIVERGENCE:g}",
        "--substitution",
        f"PerSite().varying_among('lineages', LogNormal(0.0, {CLOCK_SIGMA}))",
        "--gamma-shape", f"{GAMMA_SHAPE:g}",
        "--rate-categories", str(RATE_CATEGORIES),
        "--invariant", f"{INVARIANT:g}",
        "--seed", str(SEED + 2),
        "--parallel", str(PARALLEL),
    ], nn)

    if TOOLS_FORMAT:
        run([ZOMBI2, "tools", "format", str(out),
             "--format", "homology", "markers", "--quiet"], nn)

    print(f"[{nn}] ok -> {out}", flush=True)
    return "ok"


def main() -> None:
    if not Path(ZOMBI2).is_file():
        sys.exit(f"error: zombi2 not found at {ZOMBI2}")

    bases = sorted(BASE_DIR.glob("[0-9][0-9].fasta"))
    if not bases:
        sys.exit(f"error: no NN.fasta in {BASE_DIR}")

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    workers = max(1, min(WORKERS, len(bases)))
    print(f"{len(bases)} bases · {workers} concurrent · "
          f"{PARALLEL} sequences workers each -> {OUT_ROOT}\n", flush=True)

    status: dict[str, str] = {}
    failed: list[str] = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(run_base, f): f.stem for f in bases}
        for fut in as_completed(futures):
            nn = futures[fut]
            try:
                status[nn] = fut.result()
            except ZombiError as exc:
                failed.append(f"{nn}: {exc}")
                print(f"[{nn}] FAILED — {exc}", flush=True)

    done = sum(1 for s in status.values() if s == "ok")
    skipped = sum(1 for s in status.values() if s == "skipped")
    print(f"\ndone: {done} run, {skipped} skipped, {len(failed)} failed -> {OUT_ROOT}")
    if failed:
        for f in failed:
            print(f"  {f}")
        sys.exit(1)


if __name__ == "__main__":
    main()
