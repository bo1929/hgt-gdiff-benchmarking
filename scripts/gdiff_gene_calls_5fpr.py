#!/usr/bin/env python3
"""Per-positive-gene calls at the 5% FPR operating points."""
from __future__ import annotations
import argparse
import csv, collections, math
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
REPS=ROOT/'replicates'
TAB=chr(9); NL=chr(10)
RANGER_THRESHOLD=0.6923
GDIFF_THRESHOLD=0.024883
CONFIG='k25-w29-h10-frac100-probes16'
ap=argparse.ArgumentParser(); ap.add_argument('--out', default=str(ROOT/'analysis/data/gene_recall_5fpr.tsv')); args=ap.parse_args()

def parse_calls(path, threshold):
    by=collections.defaultdict(list)
    lines=path.read_text().splitlines()
    header=None
    for line in lines:
        if not line.strip() or line.startswith('#'): continue
        if header is None:
            header=line.split(TAB); continue
        f=line.split(TAB)
        if len(f)!=len(header): continue
        r=dict(zip(header,f))
        try:
            p=float(r['p_tail'])
        except Exception: continue
        if p>threshold: continue
        by[r['seq']].append((int(r['start']),int(r['end'])))
    return by

def coverage_for_genes(calls, genes):
    # genes: list of dicts with _start,_end; returns dict id->covered bp
    calls=sorted(calls)
    genes=sorted(genes, key=lambda g:g['_start'])
    ci=0; active=[]; out={}
    for g in genes:
        gs=g['_start']; ge=g['_end']
        while ci<len(calls) and calls[ci][0]<=ge:
            active.append(calls[ci]); ci+=1
        active=[c for c in active if c[1]>=gs]
        ov=[]
        for s,e in active:
            if s>ge: continue
            a=max(s,gs); b=min(e,ge)
            if a<=b: ov.append((a,b))
        ov.sort()
        total=0; cur=None
        for a,b in ov:
            if cur is None: cur=[a,b]
            elif a<=cur[1]+1: cur[1]=max(cur[1],b)
            else:
                total+=cur[1]-cur[0]+1; cur=[a,b]
        if cur is not None: total+=cur[1]-cur[0]+1
        out[g['_id']]=total
    return out

rows=[]
for rep in sorted(p for p in REPS.glob('*/*') if p.is_dir()):
    tf=rep/'results/ranger-gene-scores__true-st__iqtree-gtrg-ufboot1000/bp-gene-scores.tsv'
    trows=list(csv.DictReader(open(tf),delimiter=TAB))
    pos=[r for r in trows if r['pair_type']=='target' and r['positive']=='1']
    if not pos: continue
    # attach ids and coords
    for i,r in enumerate(pos):
        r['_id']=i; r['_start']=int(r['start']); r['_end']=int(r['end']); r['_cov']=0
    by_pair=collections.defaultdict(list)
    for r in pos: by_pair[(r['owner'],r['corresponding'])].append(r)
    for (owner,corr), gs in by_pair.items():
        path=rep/'results'/('gdiff-detect__'+CONFIG)/f'{owner}__{corr}.tsv'
        calls_by=parse_calls(path, GDIFF_THRESHOLD)
        gbyseq=collections.defaultdict(list)
        for g in gs: gbyseq[g['seqid']].append(g)
        for seq, gseq in gbyseq.items():
            cov=coverage_for_genes(calls_by.get(seq,[]), gseq)
            for g in gseq: g['_cov']=cov.get(g['_id'],0)
    for r in pos:
        dg=float(r['d_gene']); ds=float(r['d_species'])
        rel=abs(dg-ds)/ds*100
        present=r['ranger_present']=='1'
        score=float(r['ranger_nonS_support']) if present else 0.0
        ranger_called=int(present and score>=RANGER_THRESHOLD)
        cov=min(r['_cov'],int(r['gene_bp']))
        frac=cov/int(r['gene_bp']) if int(r['gene_bp'])>0 else 0.0
        gdiff_called=int(frac>0.5)
        rows.append((r['condition'],r['rep'],r['pair_type'],r['owner'],r['corresponding'],r['family'],r['copy_id'],r['category'],r['distance_change'],r['d_gene'],r['d_species'],f'{rel:.8f}',r['gene_bp'],f'{score:.8f}',r['ranger_present'],ranger_called,cov,f'{frac:.8f}',gdiff_called))

header=['condition','rep','pair_type','owner','corresponding','family','copy_id','category','distance_change','d_gene','d_species','rel_change_pct','gene_bp','ranger_score','ranger_present','ranger_called','gdiff_covered_bp','gdiff_coverage','gdiff_called']
out=Path(args.out); out.parent.mkdir(parents=True, exist_ok=True)
with open(out,'w') as o:
    o.write(TAB.join(header)+NL)
    for r in rows: o.write(TAB.join(map(str,r))+NL)
print('positive rows',len(rows),'ranger called',sum(r[15] for r in rows),'gdiff called',sum(r[18] for r in rows))
