#!/usr/bin/env python3
"""Build the gene-copy truth table for the current benchmark.

Truth unit: (owner genome, corresponding genome, gene copy, homology category).
positive = gene-tree distance != species-tree distance under the tolerance rule.
A is a separate category; I is intergenic and is not emitted.
"""
from __future__ import annotations
import argparse, collections, math, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from utils import parse_newick, patristic_distances

from zombi2.genomes.nucleotide import read_nucleotide_genomes
from zombi2.tree import read_newick

REPLICATES = ROOT/'replicates'
CATS = ('S','Sx','T','Tx','D','Dx')
TAB = chr(9)
REL_TOL = 1e-6
ABS_TOL = 1e-9

def read_tsv(path):
    lines = path.read_text().splitlines()
    if not lines: return []
    header = lines[0].split(TAB)
    return [dict(zip(header, line.split(TAB))) for line in lines[1:] if line.strip()]

def read_names(gdir):
    names = {}
    for r in read_tsv(gdir/'names.tsv'):
        names[r['node']] = r['name']
    return names

def read_fates(path):
    out = {}
    for r in read_tsv(path):
        out[r['lineage']] = r['fate']
    return out

def recovery_map(rep):
    tree, _ = read_newick((rep/'species/species_complete.nwk').read_text(),
                          tip_fates=read_fates(rep/'species/species_fates.tsv'))
    _, _, tip_of, _ = read_nucleotide_genomes(rep/'genomes', tree)._recover()
    return tip_of

def gene_coords(rep, names):
    gdir = rep/'genomes'
    tip_of = recovery_map(rep)
    coords = {}
    for node in names:
        path = gdir/'gff'/f'genome_{node}.gff'
        for line in path.read_text().splitlines():
            if line.startswith('#'): continue
            f = line.split(TAB)
            if len(f) < 9 or f[2] != 'gene': continue
            attrs = {}
            for kv in f[8].split(';'):
                if '=' in kv:
                    k, v = kv.split('=', 1); attrs[k] = v
            gid = tip_of.get((int(attrs['family']), int(attrs['copy'])))
            if gid is None: continue
            coords[f'{node}_g{gid}'] = (f[0], int(f[3]), int(f[4]), f[6])
    return coords

def get_dist(d, a, b):
    return d.get((a,b), d.get((b,a)))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--condition'); ap.add_argument('--rep')
    ap.add_argument('--limit', type=int, default=0)
    args = ap.parse_args()
    reps = sorted(p for p in REPLICATES.glob('*/*') if p.is_dir())
    if args.condition: reps = [p for p in reps if p.parent.name == args.condition]
    if args.rep: reps = [p for p in reps if p.name == args.rep]
    if args.limit: reps = reps[:args.limit]
    outdir = ROOT/'resource-use/gene-truth'
    outdir.mkdir(parents=True, exist_ok=True)
    summary = []
    for rep in reps:
        rd = rep/'genomes'
        names = read_names(rd)
        name_to_node = {v:k for k,v in names.items()}
        coords = gene_coords(rep, names)
        pair_rows = {}
        for path, ptype in ((rep/'selected_pairs.tsv','target'), (rep/'control_pairs.tsv','control')):
            if not path.is_file(): continue
            for r in read_tsv(path):
                on = name_to_node.get(r['x'], r['x'])
                cn = name_to_node.get(r['y'], r['y'])
                key = (on, cn)
                if key in pair_rows and pair_rows[key][0] == 'target': continue
                pair_rows[key] = (ptype, r['x'], r['y'])
        pairs = [(k[0], k[1], v[0], v[1], v[2]) for k,v in sorted(pair_rows.items(), key=lambda kv: (kv[1][2], kv[1][1]))]
        sp = patristic_distances(parse_newick((rep/'species/species_complete.nwk').read_text()))
        pair_sp = {}
        for on, cn, *_ in pairs:
            d = get_dist(sp, on, cn)
            pair_sp[(on,cn)] = d
        rows = []
        for path in sorted((rd/'homology').glob('homology_fam*.tsv')):
            fam = int(path.stem.split('fam')[1])
            lines = path.read_text().splitlines()
            if not lines: continue
            labels = lines[0].split(TAB)[1:]
            matrix = {}
            for line in lines[1:]:
                f = line.split(TAB)
                if f and f[0]: matrix[f[0]] = f[1:]
            by_node = collections.defaultdict(list)
            for lab in labels: by_node[lab.split('_')[0]].append(lab)
            # gene-tree distances, only if this family has a corresponding copy
            gdist = None
            gtree = rd/'gene_trees'/f'gene_tree_fam{fam}_extant.nwk'
            if gtree.is_file():
                gdist = patristic_distances(parse_newick(gtree.read_text()))
            for on, cn, ptype, owner_name, corr_name in pairs:
                copies = by_node.get(on, [])
                if not copies: continue
                rc = by_node.get(cn, [])
                if not rc:
                    for c in copies:
                        coord = coords.get(c)
                        if coord is None: continue
                        rows.append((rep.parent.name, rep.name, ptype, owner_name, corr_name, fam, c, 'A',
                                     coord[0], coord[1], coord[2], coord[3], coord[2]-coord[1]+1,
                                     0, '', 'NA', 'NA', 'NA', 'NA', on, cn, 'NA'))
                    continue
                for c in copies:
                    cols = {lab:i for i,lab in enumerate(labels)}
                    groups = collections.defaultdict(list)
                    for p in rc:
                        j = cols.get(p)
                        if j is None: continue
                        vals = matrix.get(c)
                        if vals is None or j >= len(vals): continue
                        cat = vals[j]
                        if cat in CATS: groups[cat].append(p)
                    coord = coords.get(c)
                    if coord is None: continue
                    for cat in CATS:
                        ps = groups.get(cat)
                        if not ps: continue
                        ds = []
                        if gdist is not None:
                            for p in ps:
                                d = get_dist(gdist, c, p)
                                if d is not None: ds.append(d)
                        dg = min(ds) if ds else None
                        dsp = pair_sp.get((on,cn))
                        if dg is None or dsp is None:
                            eq = 'NA'; pos = 'NA'; dgs = 'NA'; side = 'NA'
                        else:
                            eq = 'true' if math.isclose(dg, dsp, rel_tol=REL_TOL, abs_tol=ABS_TOL) else 'false'
                            pos = '0' if eq == 'true' else '1'
                            if cat == 'Sx': pos = 'NA'
                            dgs = f'{dg:.12g}'
                            side = 'equal' if eq == 'true' else ('low' if dg < dsp else 'high')
                        rows.append((rep.parent.name, rep.name, ptype, owner_name, corr_name, fam, c, cat,
                                     coord[0], coord[1], coord[2], coord[3], coord[2]-coord[1]+1,
                                     len(ps), ';'.join(sorted(ps)), dgs,
                                     f'{dsp:.12g}' if dsp is not None else 'NA', eq, pos, on, cn, side))
        header = ['condition','rep','pair_type','owner','corresponding','family','copy_id','category',
                  'seqid','start','end','strand','gene_bp','n_partners','partner_copies',
                  'd_gene','d_species','distance_equal','positive','owner_node','corresponding_node','distance_change']
        rows.sort(key=lambda r:(r[3],r[4],int(r[5]),r[6],CATS.index(r[7]) if r[7] in CATS else 99))
        out = rep/'gene-truth.tsv'
        with open(out,'w') as fh:
            fh.write(TAB.join(header)+chr(10))
            for r in rows: fh.write(TAB.join(map(str,r))+chr(10))
        c = collections.Counter()
        for r in rows: c[(r[2],r[7],r[17])]+=1
        for (ptype,cat,eq),n in sorted(c.items()):
            summary.append((rep.parent.name, rep.name, ptype, cat, eq, n))
        print(f'{rep.parent.name}/{rep.name}: {len(rows)} rows', flush=True)
    with open(outdir/'summary.tsv','w') as fh:
        fh.write(TAB.join(['condition','rep','pair_type','category','distance_equal','n'])+chr(10))
        for row in summary: fh.write(TAB.join(map(str,row))+chr(10))
    agg = collections.Counter()
    for cond,rep,ptype,cat,eq,n in summary: agg[(cond,ptype,cat,eq)] += n
    with open(outdir/'categories-by-condition.tsv','w') as fh:
        fh.write(TAB.join(['condition','pair_type','category','distance_equal','n'])+chr(10))
        for row,n in sorted(agg.items()): fh.write(TAB.join(map(str,[*row,n]))+chr(10))
    agg2 = collections.Counter()
    for cond,rep,ptype,cat,eq,n in summary: agg2[(ptype,cat,eq)] += n
    with open(outdir/'categories-global.tsv','w') as fh:
        fh.write(TAB.join(['pair_type','category','distance_equal','n'])+chr(10))
        for row,n in sorted(agg2.items()): fh.write(TAB.join(map(str,[*row,n]))+chr(10))
    print('wrote',outdir, flush=True)

if __name__ == '__main__':
    main()