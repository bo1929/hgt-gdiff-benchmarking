#!/usr/bin/env python3
"""Join the RANGER gene-level projection to the gene truth table."""
from __future__ import annotations
import argparse, collections, csv, statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPLICATES = ROOT/'replicates'
OUT = 'results/ranger-gene-scores__true-st__iqtree-gtrg-ufboot1000/gene-scores.tsv'
TAB = chr(10)

def read_tsv(path):
    lines=path.read_text().splitlines()
    if not lines: return [], []
    header=lines[0].split('\t')
    rows=[dict(zip(header,l.split('\t'))) for l in lines[1:] if l.strip()]
    return header, rows

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--condition'); ap.add_argument('--rep'); ap.add_argument('--limit',type=int,default=0)
    ap.add_argument('--pairs-root', default=None,
                    help='optional root: <pairs-root>/<condition>/<rep>/pairs.tsv')
    ap.add_argument('--out-root', default=None,
                    help='optional root: <out-root>/<condition>/<rep>/gene-scores.tsv')
    ap.add_argument('--summary-dir', default=None,
                    help='optional directory for summary.tsv')
    args=ap.parse_args()
    reps=sorted(p for p in REPLICATES.glob('*/*') if p.is_dir())
    if args.condition: reps=[p for p in reps if p.parent.name==args.condition]
    if args.rep: reps=[p for p in reps if p.name==args.rep]
    if args.limit: reps=reps[:args.limit]
    header=[]
    summary=[]
    for rep in reps:
        tf=rep/'gene-truth.tsv'
        pf=(Path(args.pairs_root)/rep.parent.name/rep.name/'pairs.tsv') if args.pairs_root else rep/'results/ranger-gene-scores__true-st__iqtree-gtrg-ufboot1000/pairs.tsv'
        if not tf.is_file() or not pf.is_file():
            print('skip',rep, 'missing', not tf.is_file(), not pf.is_file(), flush=True); continue
        if not header:
            header=read_tsv(tf)[0]
            out_header=header+['ranger_S_support','ranger_D_support','ranger_T_support','ranger_nonS_support','ranger_cells','ranger_present']
        _, trows=read_tsv(tf)
        _, prows=read_tsv(pf)
        pd=collections.defaultdict(lambda: collections.defaultdict(float))
        pcells={}
        ppartners=collections.defaultdict(set)
        for r in prows:
            key=(r['owner'],r['corresponding'],r['family'],r['copy_id'])
            pd[key][r['class']]+=float(r['support'])
            pcells[key]=max(pcells.get(key,0), int(r['n_rootings']) if r['n_rootings'].isdigit() else 0)
            for p in r['partner_copies'].split(';'):
                if p: ppartners[key].add((r['class'],p))
        rows=[]; groups=collections.defaultdict(list)
        for t in trows:
            key=(t['owner'],t['corresponding'],t['family'],t['copy_id'])
            vals=pd.get(key)
            if vals:
                S=vals.get('S',0.0); D=vals.get('D',0.0); T=vals.get('T',0.0)
                ns=D+T
                row=[t[h] for h in header]+[f'{S:.6f}',f'{D:.6f}',f'{T:.6f}',f'{ns:.6f}',str(pcells.get(key,0)),'1']
                groups[(t['condition'],t['rep'],t['pair_type'],t['category'],t['positive'])].append((ns,S,D,T))
            else:
                row=[t[h] for h in header]+['NA','NA','NA','NA','0','0']
            rows.append(row)
        out=(Path(args.out_root)/rep.parent.name/rep.name/'gene-scores.tsv') if args.out_root else rep/OUT
        out.parent.mkdir(parents=True,exist_ok=True)
        with open(out,'w') as fh:
            fh.write('\t'.join(out_header)+TAB)
            for r in rows: fh.write('\t'.join(map(str,r))+TAB)
        for g, vals in groups.items():
            ns=[v[0] for v in vals]
            summary.append((*g, len(vals), len(ns), sum(1 for x in ns if x>0), f'{statistics.mean(ns):.6f}', f'{statistics.median(ns):.6f}', f'{max(ns):.6f}', f'{statistics.mean(v[1] for v in vals):.6f}', f'{statistics.mean(v[2] for v in vals):.6f}', f'{statistics.mean(v[3] for v in vals):.6f}'))
        print(rep.parent.name,rep.name,len(rows),'rows',flush=True)
    outdir=Path(args.summary_dir) if args.summary_dir else ROOT/'results/ranger-gene-scores'; outdir.mkdir(parents=True,exist_ok=True)
    with open(outdir/'summary.tsv','w') as fh:
        fh.write('\t'.join(['condition','rep','pair_type','category','positive','n','n_with_ranger','n_nonS_gt0','mean_nonS','median_nonS','max_nonS','mean_S','mean_D','mean_T'])+TAB)
        for r in summary: fh.write('\t'.join(map(str,r))+TAB)
    # condition aggregate
    agg=collections.defaultdict(list)
    for r in summary:
        # condition, pair_type, category, positive, n; skip per-rep columns by re-aggregating not possible from means; recompute from rows omitted here
        pass
    print('wrote',outdir,flush=True)

if __name__ == '__main__':
    main()