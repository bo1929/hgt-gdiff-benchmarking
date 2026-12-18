#!/usr/bin/env python3
"""Infer gene trees with IQ-TREE for current ZOMBI2 HGT Benchmarking replicates.

This step needs ZOMBI2's recovery map for copy labels, but no RANGER binary.

Writes under each replicate:
    results/ranger-gene-trees__iqtree-gtrg-ufboot1000/
        genes/fam<F>.fasta
        trees/fam<F>.nwk
        recovery.tsv
        manifest.tsv
        params.json
        build.log
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures as cf
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

try:
    from zombi2.genomes.nucleotide import read_nucleotide_genomes
    from zombi2.tree import read_newick
except ImportError:
    env = Path(__file__).resolve().parent.parent / ".venv/bin/python"
    if env.is_file() and Path(sys.executable) != env:
        os.execv(str(env), [str(env), *sys.argv])
    raise

ROOT = Path(__file__).resolve().parent.parent
REPLICATES = ROOT / "replicates"
OUT_DIR = "results/ranger-gene-trees__iqtree-gtrg-ufboot1000"
IQTREE = Path.home() / "micromamba/envs/phlag/bin/iqtree"
TIME_BIN = "/usr/bin/time"
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs


def load_records(rep: Path):
    """Return family -> list of (node, contig, start, end, strand, gid)."""
    names = {}
    with open(rep / "genomes/names.tsv") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_node, i_name = header.index("node"), header.index("name")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            names[f[i_node]] = f[i_name]

    fates = {}
    with open(rep / "species/species_fates.tsv") as fh:
        fh.readline()
        for line in fh:
            node, fate = line.rstrip("\n").split("\t")[:2]
            fates[node] = fate
    tree, _ = read_newick((rep / "species/species_complete.nwk").read_text(), tip_fates=fates)
    _, _, tip_of, _ = read_nucleotide_genomes(rep / "genomes", tree)._recover()

    families = collections.defaultdict(list)
    unresolved = 0
    n_gff_genes = 0
    for gff in sorted((rep / "genomes/gff").glob("genome_n*.gff")):
        node = re.search(r"genome_(n\d+)\.gff", gff.name).group(1)
        if node not in names:
            continue
        for line in open(gff):
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "gene":
                continue
            n_gff_genes += 1
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            family = int(attrs["family"])
            gid = tip_of.get((family, int(attrs["copy"])))
            if gid is None:
                unresolved += 1
                continue
            families[family].append((node, f[0], int(f[3]), int(f[4]), f[6], gid))
    return families, names, tip_of, unresolved, n_gff_genes


def write_family(rep: Path, family: int, records, genomes, genes_dir: Path, log):
    seqs = []
    for node, contig, start, end, strand, gid in records:
        if node not in genomes:
            genomes[node] = read_fasta(rep / "sequences/genomes" / f"genome_{node}.fasta")
        seq = genomes[node][contig][start - 1:end]
        if strand == "-":
            seq = seq.translate(COMP)[::-1]
        seqs.append((f"{node}_g{gid}", seq))

    labels = [label for label, _ in seqs]
    if len(set(labels)) != len(labels):
        counts = collections.Counter(labels)
        dup = [label for label, n in counts.items() if n > 1]
        log.write(f"fam{family}: duplicate copy ids {dup[:5]}\n")
    lengths = {len(seq) for _, seq in seqs}
    if len(lengths) != 1:
        log.write(f"fam{family}: mixed sequence lengths {sorted(lengths)}\n")
    path = genes_dir / f"fam{family}.fasta"
    with open(path, "w") as fh:
        for label, seq in sorted(seqs):
            fh.write(f">{label}\n{seq}\n")
    return path, len(seqs), len(lengths) == 1, sorted(lengths)[0] if lengths else 0


def infer(iqtree: Path, fasta: Path, trees_dir: Path, logs_dir: Path, log_path: Path,
          model: str, boot: int, seed: int, force: bool):
    family = fasta.stem
    tree_out = trees_dir / f"{family}.nwk"
    fam_log = logs_dir / f"{family}.log"
    if tree_out.is_file() and tree_out.stat().st_size and not force:
        if not fam_log.is_file():
            fam_log.write_text(f"reused tree: {tree_out}\n")
        return family, "reused", ""
    if sum(1 for line in open(fasta) if line.startswith(">")) < 3:
        fam_log.write_text("skipped: fewer than 3 sequences\n")
        with open(log_path, "a") as fh:
            fh.write(f"{family}: skipped, fewer than 3 sequences\n")
        return family, "skipped", ""
    with tempfile.TemporaryDirectory() as tmp:
        prefix = Path(tmp) / family
        base = [str(iqtree), "-s", str(fasta), "-m", model, "-T", "1",
                "--seed", str(seed), "--keep-ident", "--quiet", "--redo",
                "--prefix", str(prefix)]
        if boot:
            base += ["-B", str(boot)]
        cmd = [TIME_BIN, "-v", *base]
        with open(fam_log, "w") as err:
            proc = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=err, text=True)
        if proc.returncode != 0 and boot:
            base = [c for c in base if c not in ("-B", str(boot))]
            cmd = [TIME_BIN, "-v", *base]
            with open(fam_log, "a") as err:
                err.write("\n--- retry without UFBoot ---\n")
                proc = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=err, text=True)
        treefile = prefix.with_suffix(".treefile")
        with open(log_path, "a") as fh:
            fh.write(f"fam{family}: exit {proc.returncode}\n")
            if proc.returncode != 0:
                fh.write(f"{family}: iqtree exit {proc.returncode}\n")
        if proc.returncode != 0 or not treefile.is_file():
            return family, "failed", ""
        data = treefile.read_text().strip()
    tree_out.write_text(data + "\n")
    return family, "ok", data


def write_manifest(out: Path, families, genes_dir: Path, trees_dir: Path):
    with open(out / "manifest.tsv", "w") as fh:
        fh.write("family\tcopies\tgenomes\tlength\tequal_length\tsequences\ttree\n")
        for family in sorted(families):
            fasta = genes_dir / f"fam{family}.fasta"
            if not fasta.is_file():
                continue
            labels, lengths = [], []
            for line in open(fasta):
                if line.startswith(">"):
                    labels.append(line[1:].strip())
                else:
                    lengths.append(len(line.strip()))
            tree = trees_dir / f"fam{family}.nwk"
            status = "ok" if tree.is_file() else ("skipped" if len(labels) < 3 else "missing")
            n_nodes = len({r[0] for r in families[family]})
            fh.write(f"{family}\t{len(labels)}\t{n_nodes}\t"
                     f"{lengths[0] if lengths else 0}\t{int(len(set(lengths)) == 1)}\t"
                     f"{fasta.name}\t{status}\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", default=None)
    ap.add_argument("--rep", default=None)
    ap.add_argument("--replicates-root", default=str(REPLICATES))
    ap.add_argument("--out-dir", default=OUT_DIR)
    ap.add_argument("--model", default="GTR+G")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--only", default="", help="comma-separated family numbers")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--iqtree", default=str(IQTREE))
    args = ap.parse_args()

    iqtree = Path(args.iqtree)
    if not iqtree.is_file():
        raise SystemExit(f"error: no IQ-TREE at {iqtree}")
    root = Path(args.replicates_root)
    if args.condition:
        reps = sorted(p for p in (root / args.condition).glob("*") if p.is_dir())
    else:
        reps = sorted(p for p in root.glob("*/*") if p.is_dir())
    if args.rep:
        reps = [p for p in reps if p.name == args.rep]
    if not reps:
        raise SystemExit("error: no replicates selected")
    wanted = {int(x) for x in args.only.split(",") if x.strip()}

    for rep in reps:
        out = rep / args.out_dir
        genes_dir, trees_dir = out / "genes", out / "trees"
        logs_dir = out / "logs"
        genes_dir.mkdir(parents=True, exist_ok=True)
        trees_dir.mkdir(parents=True, exist_ok=True)
        logs_dir.mkdir(parents=True, exist_ok=True)
        families, names, tip_of, unresolved, n_gff = load_records(rep)
        log_path = out / "build.log"
        log_path.write_text(f"replicate {rep}\nmodel {args.model} boot {args.boot} seed {args.seed}\n"
                            f"GFF genes {n_gff}; unresolved recovery ids {unresolved}\n")
        with open(out / "recovery.tsv", "w") as fh:
            fh.write("family\tcopy\tgid\n")
            for (family, copy), gid in sorted(tip_of.items()):
                if gid is not None:
                    fh.write(f"{family}\t{copy}\t{gid}\n")
        with open(out / "params.json", "w") as fh:
            json.dump({"model": args.model, "boot": args.boot, "seed": args.seed,
                       "iqtree": str(iqtree), "replicate": str(rep),
                       "gff_genes": n_gff, "unresolved_recovery_ids": unresolved},
                      fh, indent=1, sort_keys=True)
            fh.write("\n")

        todo = []
        genomes = {}
        for family, records in sorted(families.items()):
            if wanted and family not in wanted:
                continue
            if args.limit and len(todo) >= args.limit:
                break
            fasta, n, equal, length = write_family(rep, family, records, genomes, genes_dir, log_path)
            todo.append((family, fasta))
        print(f"{rep.parent.name}/{rep.name}: {len(todo)} families, {len(families)} total", flush=True)

        failures = []
        with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = {pool.submit(infer, iqtree, fasta, trees_dir, logs_dir, log_path, args.model,
                                args.boot, args.seed, args.force): family
                    for family, fasta in todo}
            for fut in cf.as_completed(futs):
                family = futs[fut]
                try:
                    _, status, _ = fut.result()
                    if status == "failed":
                        failures.append(family)
                except Exception as exc:
                    failures.append(f"{family}: {exc}")
        write_manifest(out, families, genes_dir, trees_dir)
        print(f"{rep.parent.name}/{rep.name}: {len(todo) - len(failures)} ok, "
              f"{len(failures)} failed", flush=True)
        if failures:
            print(f"  failures: {failures[:10]}", file=sys.stderr)


if __name__ == "__main__":
    main()
