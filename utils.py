"""Shared helpers for the zombi2-based gdiff benchmark pipeline.

Everything here parses zombi2's own output files (species/, genomes/) or
gdiff detect output. Evolutionary relationships are NOT derived here -- they
come from zombi2's own tables (genomes/homology/, genomes/markers.tsv).
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path


def read_tsv(path: Path | str) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fail(msg: str):
    sys.exit(f"error: {msg}")


# ---------------------------------------------------------------- species tree

class SpeciesTree:
    """Lineage tree rebuilt from species/species_events.tsv.

    Only used for things zombi2 does not tabulate itself: which lineages are
    extant (species_fates.tsv) and which extant lineages descend from an event
    lineage (for the transfer-event report).
    """

    def __init__(self, run_dir: Path | str):
        run_dir = Path(run_dir)
        events = read_tsv(run_dir / "species" / "species_events.tsv")
        fates = read_tsv(run_dir / "species" / "species_fates.tsv")
        self.extant = [r["lineage"] for r in fates if r["fate"] == "extant"]
        if not self.extant:
            fail(f"no extant lineages in {run_dir}/species/species_fates.tsv")

        self.parent: dict[str, str] = {}
        for row in events:
            parent = row["parents"]
            for child in row["children"].split(";"):
                if child:
                    self.parent[child] = parent

    def descends_from(self, lineage: str, ancestor: str) -> bool:
        node = lineage
        while node:
            if node == ancestor:
                return True
            node = self.parent.get(node)
        return False


# ------------------------------------------------------------------ newick

class NwkNode:
    __slots__ = ("name", "length", "children")

    def __init__(self, name="", length=0.0, children=None):
        self.name = name
        self.length = length
        self.children = children or []


def parse_newick(text: str) -> NwkNode:
    """Minimal Newick parser (names, branch lengths, no support values)."""
    text = text.strip().rstrip(";")
    pos = 0

    def parse_subtree() -> NwkNode:
        nonlocal pos
        children = []
        if text[pos] == "(":
            pos += 1
            while True:
                children.append(parse_subtree())
                if text[pos] == ",":
                    pos += 1
                elif text[pos] == ")":
                    pos += 1
                    break
        name = ""
        while pos < len(text) and text[pos] not in ",):":
            if text[pos] == ":":
                break
            name += text[pos]
            pos += 1
        length = 0.0
        if pos < len(text) and text[pos] == ":":
            pos += 1
            start = pos
            while pos < len(text) and text[pos] not in ",):":
                pos += 1
            length = float(text[start:pos])
        return NwkNode(name.strip(), length, children)

    return parse_subtree()


def patristic_distances(root: NwkNode) -> dict[tuple[str, str], float]:
    """Pairwise leaf-to-leaf distances (small trees only). Keys are
    (a, b) with a < b in first-encounter order."""
    depths: dict[str, float] = {}
    paths: dict[str, list[tuple[int, float]]] = {}

    def walk(node, depth, path):
        node_id = id(node)
        if not node.children:
            depths[node.name] = depth
            paths[node.name] = path + [(node_id, depth)]
            return
        for c in node.children:
            walk(c, depth + c.length, path + [(node_id, depth)])

    walk(root, 0.0, [])
    out = {}
    names = list(depths)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            # last common node on the two root-to-leaf paths
            d_mrca = 0.0
            for (ia, da), (ib, db) in zip(paths[a], paths[b]):
                if ia == ib:
                    d_mrca = da
                else:
                    break
            out[(a, b)] = depths[a] + depths[b] - 2 * d_mrca
    return out


# ----------------------------------------------------------- FASTA / sequence

def read_fasta(path: Path | str) -> dict[str, str]:
    try:
        from zombi2.genomes.gff import read_fasta as z2_read_fasta
        return z2_read_fasta(path)
    except ImportError:
        pass
    seqs: dict[str, str] = {}
    name = None
    parts: list[str] = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(parts)
            name = line[1:].split()[0]
            parts = []
        elif name is not None:
            parts.append(line.strip())
    if name is not None:
        seqs[name] = "".join(parts)
    return seqs


def p_distance(a: str, b: str) -> float:
    """Proportion of differing sites (Hamming / length) on equal-length strings."""
    la = len(a)
    if la != len(b):
        fail(f"sequence length mismatch ({la} vs {len(b)} bp)")
    if la == 0:
        return 0.0
    return sum(x != y for x, y in zip(a, b)) / la


def min_lineage_p_distance(seqs: dict[str, str], q: str, r: str) -> float | None:
    """Min p-distance between any copy of lineage q and any copy of lineage r."""
    q_names = [n for n in seqs if n.split("_")[0] == q]
    r_names = [n for n in seqs if n.split("_")[0] == r]
    if not q_names or not r_names:
        return None
    best = None
    for qn in q_names:
        qa = seqs[qn]
        for rn in r_names:
            rb = seqs[rn]
            if len(qa) != len(rb):
                continue
            d = sum(x != y for x, y in zip(qa, rb)) / len(qa)
            if best is None or d < best:
                best = d
    return best


def read_distance_matrix(path: Path | str) -> tuple[list[str], list[list[float]]]:
    """Read a square distance matrix TSV (header row + one row per copy)."""
    lines = Path(path).read_text().splitlines()
    if not lines:
        fail(f"empty distance matrix: {path}")
    names = [c for c in lines[0].split("\t") if c]
    mat: list[list[float]] = []
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) < len(names) + 1:
            fail(f"malformed distance matrix row in {path}")
        mat.append([float(x) for x in parts[1:1 + len(names)]])
    if len(mat) != len(names):
        fail(f"non-square distance matrix in {path}")
    return names, mat


def min_lineage_matrix_distance(
    names: list[str], mat: list[list[float]], q: str, r: str,
) -> float | None:
    """Min matrix entry between any copy of lineage q and any copy of lineage r."""
    q_idxs = [i for i, n in enumerate(names) if n.split("_")[0] == q]
    r_idxs = [i for i, n in enumerate(names) if n.split("_")[0] == r]
    if not q_idxs or not r_idxs:
        return None
    best = None
    for qi in q_idxs:
        for ri in r_idxs:
            d = mat[qi][ri]
            if best is None or d < best:
                best = d
    return best


# Relation labels written by ground_truth.py
REL_INTERGENIC = "I"
REL_ABSENT = "A"

# Per-family copy distance matrices under <run>/summary/gene_dist/
GENE_DIST_DIR = "gene_dist"


def _tree_leaves(node) -> list[str]:
    if not node.children:
        return [node.name]
    out = []
    for child in node.children:
        out.extend(_tree_leaves(child))
    return out


def _square_matrix(names: list[str], dists: dict) -> list[list[float]]:
    n = len(names)
    mat = [[0.0] * n for _ in range(n)]
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            if i == j:
                continue
            key = (a, b) if (a, b) in dists else (b, a)
            mat[i][j] = dists[key]
    return mat


def _write_dist_matrix(path: Path, names: list[str], mat: list[list[float]]) -> None:
    with open(path, "w") as fh:
        fh.write("\t" + "\t".join(names) + "\n")
        for name, row in zip(names, mat):
            fh.write(name + "\t" + "\t".join(f"{x:.8g}" for x in row) + "\n")


def _p_distances(names: list[str], seqs: dict[str, str]) -> dict[tuple[str, str], float]:
    out: dict[tuple[str, str], float] = {}
    for i, a in enumerate(names):
        sa = seqs[a]
        for b in names[i + 1:]:
            out[(a, b)] = p_distance(sa, seqs[b])
    return out


def _family_ids(run_dir: Path) -> list[int]:
    markers = run_dir / "genomes" / "markers.tsv"
    genes = run_dir / "genomes" / "genes.tsv"
    if markers.is_file():
        return [int(r["family"]) for r in read_tsv(markers)]
    if genes.is_file():
        return [int(r["family"]) for r in read_tsv(genes)]
    fail("no genomes/markers.tsv or genomes/genes.tsv")


def _load_nucleotide_genomes(run_dir: Path):
    try:
        from zombi2.genomes.nucleotide import read_nucleotide_genomes
        from zombi2.tree import read_newick
    except ImportError:
        fail("zombi2 not importable (pip install -e ./zombi2)")
    nwk = run_dir / "genomes" / "species_complete.nwk"
    if not nwk.is_file():
        nwk = run_dir / "species" / "species_complete.nwk"
    if not nwk.is_file():
        fail("no species_complete.nwk")
    tree = read_newick(nwk.read_text())[0]
    return read_nucleotide_genomes(run_dir / "genomes", tree)


def gene_dist_path(run_dir: Path | str) -> Path:
    return Path(run_dir) / "summary" / GENE_DIST_DIR


def build_gene_distances(run_dir: Path | str, out_dir: Path | str | None = None) -> Path:
    """Write per-family patristic and sequence distance matrices.

    Output layout (under summary/gene_dist/):
      index.tsv          family, block, n_copies, patristic, sequence
      fam<N>.pat.tsv     patristic distances (subst/site on block phylogram)
      fam<N>.seq.tsv     sequence p-distances (on extant alignments)
    """
    run_dir = Path(run_dir)
    out_dir = Path(out_dir) if out_dir else gene_dist_path(run_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    phylo = run_dir / "sequences" / "phylograms"
    aln_dir = run_dir / "sequences" / "alignments"
    if not phylo.is_dir():
        fail(f"missing {phylo} - run sequences first")
    if not aln_dir.is_dir():
        fail(f"missing {aln_dir} - run sequences first")

    genomes = _load_nucleotide_genomes(run_dir)
    n_pat = n_seq = n_skip = 0
    with open(out_dir / "index.tsv", "w") as index:
        index.write("family\tblock\tn_copies\tpatristic\tsequence\n")
        for fam in _family_ids(run_dir):
            try:
                block = genomes.block_of(fam)
            except (KeyError, LookupError):
                n_skip += 1
                continue

            nwk = phylo / f"phylogram_block{block}_extant.nwk"
            fasta = aln_dir / f"block{block}.fasta"
            if not nwk.is_file() or not fasta.is_file():
                n_skip += 1
                continue

            tree = parse_newick(nwk.read_text())
            names = _tree_leaves(tree)
            seqs = read_fasta(fasta)
            missing = [n for n in names if n not in seqs]
            if missing:
                fail(f"family {fam}: alignment {fasta.name} missing copies: "
                     f"{', '.join(missing[:3])}"
                     f"{'...' if len(missing) > 3 else ''}")

            pat_file = f"fam{fam}.pat.tsv"
            seq_file = f"fam{fam}.seq.tsv"
            _write_dist_matrix(out_dir / pat_file, names,
                               _square_matrix(names, patristic_distances(tree)))
            _write_dist_matrix(out_dir / seq_file, names,
                               _square_matrix(names, _p_distances(names, seqs)))
            n_pat += 1
            n_seq += 1
            index.write(f"{fam}\t{block}\t{len(names)}\t{pat_file}\t{seq_file}\n")

    print(f"gene_dist: {n_pat} patristic + {n_seq} sequence matrices -> {out_dir}/ "
          f"({n_skip} families skipped)", file=sys.stderr)
    return out_dir


class GeneDist:
    """Lookup copy-resolved distances from summary/gene_dist/."""

    def __init__(self, run_dir: Path | str, *, dist: str = "patristic",
                 input_dir: Path | str | None = None):
        if dist not in ("patristic", "sequence"):
            fail(f"dist must be patristic or sequence, not {dist!r}")
        self.dist_dir = gene_dist_path(run_dir)
        self.input_dir = Path(input_dir) if input_dir else Path(run_dir)
        col = dist
        index_path = self.dist_dir / "index.tsv"
        if not index_path.is_file():
            fail(f"missing {index_path} - run simulate.py first")
        self._matrix_path: dict[str, str] = {}
        self._block: dict[str, str] = {}
        for row in read_tsv(index_path):
            rel = row.get(col, "")
            if rel:
                self._matrix_path[row["family"]] = rel
            if row.get("block"):
                self._block[row["family"]] = row["block"]
        self._cache: dict[str, tuple[list[str], list[list[float]]]] = {}
        self._aln_cache: dict[str, dict[str, str]] = {}

    def _matrix(self, fam: str) -> tuple[list[str], list[list[float]]] | None:
        if not fam or fam == "0":
            return None
        rel = self._matrix_path.get(fam)
        if not rel:
            return None
        if rel not in self._cache:
            self._cache[rel] = read_distance_matrix(self.dist_dir / rel)
        return self._cache[rel]

    def distance(self, fam: str, q: str, r: str) -> float | None:
        cached = self._matrix(fam)
        if not cached:
            return None
        names, mat = cached
        return min_lineage_matrix_distance(names, mat, q, r)

    def copy_distance(self, fam: str, q_label: str, r: str) -> float | None:
        """Distance from one query copy to the closest ref copy of lineage r."""
        cached = self._matrix(fam)
        if not cached or not q_label:
            return None
        names, mat = cached
        if q_label not in names:
            return None
        qi = names.index(q_label)
        r_idxs = [i for i, n in enumerate(names) if n.split("_")[0] == r]
        if not r_idxs:
            return None
        return min(mat[qi][ri] for ri in r_idxs)

    def pair_distance(self, fam: str, q_label: str, r_label: str) -> float | None:
        cached = self._matrix(fam)
        if not cached:
            return None
        names, mat = cached
        if q_label not in names or r_label not in names:
            return None
        return mat[names.index(q_label)][names.index(r_label)]

    def block_of(self, fam: str) -> str | None:
        return self._block.get(fam)

    def alignment_seqs(self, fam: str) -> dict[str, str] | None:
        block = self.block_of(fam)
        if block is None:
            return None
        if block not in self._aln_cache:
            path = self.input_dir / "sequences" / "alignments" / f"block{block}.fasta"
            if not path.is_file():
                return None
            self._aln_cache[block] = read_fasta(path)
        return self._aln_cache[block]


def match_genome_interval_copy(
    genome_seq: str, start: int, end: int,
    aln_seqs: dict[str, str], lineage: str,
) -> str | None:
    """Return the alignment copy label whose sequence equals genome[start:end]."""
    seg = genome_seq[start:end]
    if not seg:
        return None
    la = len(seg)
    best_name = None
    best_mism = None
    for name, aln in aln_seqs.items():
        if name.split("_")[0] != lineage or len(aln) != la:
            continue
        mism = sum(a != b for a, b in zip(seg, aln))
        if best_mism is None or mism < best_mism:
            best_mism, best_name = mism, name
    return best_name if best_mism == 0 else None


# ------------------------------------------------------------------ gdiff I/O

# gdiff detect columns (v0.10; coordinates are 1-based inclusive).
# threshold = NA marks the whole-query row.
DETECT_COLUMNS = ["seq", "start", "end", "L", "reference", "threshold",
                  "side", "d", "d_seq", "p_tail"]


def read_gdiff_detect(path: Path | str) -> list[dict]:
    header = None
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header = fields
                if header != DETECT_COLUMNS:
                    fail(f"{path}: expected {DETECT_COLUMNS}, got {header}")
                continue
            if len(fields) != len(header):
                continue
            row = dict(zip(header, fields))
            row["start0"] = int(row["start"]) - 1
            row["end0"] = int(row["end"])  # inclusive -> half-open
            rows.append(row)
    return rows


def detect_ref_lineage(ref_id: str) -> str:
    """REF_ID in detect output is the FASTA name stored in the sketch
    (e.g. 'genome_n23.fasta'); normalize to the bare lineage ('n23')."""
    base = ref_id.rsplit("/", 1)[-1]
    if base.startswith("genome_"):
        base = base[len("genome_"):]
    for suffix in (".fasta", ".fa", ".fna", ".skc"):
        if base.endswith(suffix):
            base = base[:-len(suffix)]
    return base
