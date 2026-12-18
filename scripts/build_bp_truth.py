#!/usr/bin/env python3
"""Collapse the category-row truth table to one row per gene copy for bp weighting."""
from __future__ import annotations
import argparse, collections, csv
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
REPLICATES=ROOT/'replicates'
OUT='results/ranger-gene-scores__true-st__iqtree-gtrg-ufboot1000/bp-gene-scores.tsv'
CAT_ORDER={'S':0,'Sx':1,'T':2,'Tx':3,'D':4,'Dx':5,'A':6}

def read_tsv(path):
    with open(path) as fh:
        header=fh.readline().rstrip(chr(10)).split(chr(9))
        for line in fh:
            if line.strip(): yield dict(zip(header,line.rstrip(chr(10)).split(chr(9))))

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--condition'); ap.add_argument('--rep'); ap.add_argument('--limit',type=int,default=0)
    ap.add_argument('--scores-root', default=None,
                    help='optional root: <scores-root>/<condition>/<rep>/gene-scores.tsv')
    ap.add_argument('--out-root', default=None,
                    help='optional root: <out-root>/<condition>/<rep>/bp-gene-scores.tsv plus aggregate tables')
    args=ap.parse_args()
    reps=sorted(p for p in REPLICATES.glob('*/*') if p.is_dir())
    if args.condition: reps=[p for p in reps if p.parent.name==args.condition]
    if args.rep: reps=[p for p in reps if p.name==args.rep]
    if args.limit: reps=reps[:args.limit]
    outdir=Path(args.out_root) if args.out_root else ROOT/'results/ranger-gene-scores'; outdir.mkdir(parents=True,exist_ok=True)
    all_rows=[]; out_header=None; ndup=0; ties=0
    for rep in reps:
        tf=rep/'gene-truth.tsv'
        sf=(Path(args.scores_root)/rep.parent.name/rep.name/'gene-scores.tsv') if args.scores_root else rep/'results/ranger-gene-scores__true-st__iqtree-gtrg-ufboot1000/gene-scores.tsv'
        if not tf.is_file() or not sf.is_file():
            print('skip',rep,flush=True); continue
        trows=list(read_tsv(tf)); srows=list(read_tsv(sf))
        smap={}
        for r in srows:
            key=(r['condition'],r['rep'],r['pair_type'],r['owner'],r['corresponding'],r['family'],r['copy_id'])
            smap[key]=r
        groups=collections.defaultdict(list)
        for r in trows:
            key=(r['condition'],r['rep'],r['pair_type'],r['owner'],r['corresponding'],r['family'],r['copy_id'])
            groups[key].append(r)
        rows=[]
        for key, rs in groups.items():
            nona=[r for r in rs if r['category']!='A' and r['d_gene'] not in ('NA','')]
            if nona:
                ds=[float(r['d_gene']) for r in nona]
                mn=min(ds)
                cand=[r for r in nona if float(r['d_gene'])==mn]
                if len(cand)>1: ties+=1
                chosen=sorted(cand,key=lambda r:CAT_ORDER.get(r['category'],99))[0]
            else:
                chosen=rs[0]
            s=smap.get(key,{})
            row={k:chosen.get(k,'') for k in ['condition','rep','pair_type','owner','corresponding','family','copy_id','category','positive','seqid','start','end','strand','gene_bp','n_partners','partner_copies','d_gene','d_species','owner_node','corresponding_node','distance_change']}
            row['n_categories']=len(rs)
            row['categories_all']=';'.join(sorted({r['category'] for r in rs},key=lambda c:CAT_ORDER.get(c,99)))
            if len(rs)>1: ndup+=1
            for k in ['ranger_S_support','ranger_D_support','ranger_T_support','ranger_nonS_support','ranger_cells','ranger_present']:
                row[k]=s.get(k,'NA')
            rows.append(row)
            all_rows.append(row)
        header=['condition','rep','pair_type','owner','corresponding','family','copy_id','category','positive','seqid','start','end','strand','gene_bp','n_partners','partner_copies','d_gene','d_species','owner_node','corresponding_node','n_categories','categories_all','ranger_S_support','ranger_D_support','ranger_T_support','ranger_nonS_support','ranger_cells','ranger_present','distance_change']
        out=(Path(args.out_root)/rep.parent.name/rep.name/'bp-gene-scores.tsv') if args.out_root else rep/OUT
        out.parent.mkdir(parents=True,exist_ok=True)
        with open(out,'w') as fh:
            fh.write(chr(9).join(header)+chr(10))
            for r in rows: fh.write(chr(9).join(str(r.get(h,'')) for h in header)+chr(10))
        print(rep.parent.name,rep.name,len(rows),'copies',flush=True)
    header=['condition','rep','pair_type','owner','corresponding','family','copy_id','category','positive','seqid','start','end','strand','gene_bp','n_partners','partner_copies','d_gene','d_species','owner_node','corresponding_node','n_categories','categories_all','ranger_S_support','ranger_D_support','ranger_T_support','ranger_nonS_support','ranger_cells','ranger_present']
    with open(outdir/'bp-gene-scores.tsv','w') as fh:
        fh.write(chr(9).join(header)+chr(10))
        for r in all_rows: fh.write(chr(9).join(str(r.get(h,'')) for h in header)+chr(10))
    # summaries by condition/pair_type/category/positive
    summary=collections.defaultdict(lambda: [0,0,0])
    for r in all_rows:
        k=(r['condition'],r['pair_type'],r['category'],r['positive'])
        summary[k][0]+=1
        if r['ranger_present']=='1': summary[k][1]+=1
        if r['ranger_present']=='1' and r['ranger_nonS_support'] not in ('NA','') and float(r['ranger_nonS_support'])>0: summary[k][2]+=1
    with open(outdir/'bp-summary-by-condition.tsv','w') as fh:
        fh.write(chr(9).join(['condition','pair_type','category','positive','n','n_with_ranger','n_nonS_gt0'])+chr(10))
        for k,v in sorted(summary.items()): fh.write(chr(9).join(map(str,[*k,*v]))+chr(10))
    print('collapsed copies',len(all_rows),'multi-category',ndup,'distance ties',ties,flush=True)

if __name__=='__main__': main()