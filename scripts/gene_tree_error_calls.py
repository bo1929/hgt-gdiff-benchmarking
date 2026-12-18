#!/usr/bin/env python3
"""Per-gene calls at the 5% FPR operating points for all target genes."""
from __future__ import annotations
import argparse
import csv, collections
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
REPS=ROOT/'replicates'
TAB=chr(9); NL=chr(10)
RANGER_THRESHOLD=0.6923
GDIFF_THRESHOLD=0.024883
CONFIG='k25-w29-h10-frac100-probes16'
ap=argparse.ArgumentParser(); ap.add_argument('--out', default=str(ROOT/'analysis/data/gene_tree_error_calls.tsv')); args=ap.parse_args()

def parse_calls(path, threshold):
    by=collections.defaultdict(list)
    header=None
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith('#'): continue
        if header is None:
            header=line.split(TAB); continue
        f=line.split(TAB)
        if len(f)!=len(header): continue
        r=dict(zip(header,f))
        try: p=float(r['p_tail'])
        except Exception: continue
        if p>threshold: continue
        by[r['seq']].append((int(r['start']),int(r['end'])))
    return by

def coverage_for_genes(calls, genes):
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
    sf=rep/'results/ranger-gene-trees__iqtree-gtrg-ufboot1000/tree-status.tsv'
    status={r['family']:r.get('rf_norm','') for r in csv.DictReader(open(sf),delimiter=TAB)}
    trows=list(csv.DictReader(open(tf),delimiter=TAB))
    targ=[]
    for r in trows:
        if r['pair_type']!='target' or r['positive'] not in ('0','1'): continue
        fam='fam'+r['family']
        rf=status.get(fam)
        if rf in (None,'','NA'): continue
        r['_id']=len(targ); r['_start']=int(r['start']); r['_end']=int(r['end']); r['_cov']=0; r['_rf']=float(rf)
        targ.append(r)
    by_pair=collections.defaultdict(list)
    for r in targ: by_pair[(r['owner'],r['corresponding'])].append(r)
    for (owner,corr), gs in by_pair.items():
        path=rep/'results'/('gdiff-detect__'+CONFIG)/f'{owner}__{corr}.tsv'
        calls_by=parse_calls(path, GDIFF_THRESHOLD)
        gbyseq=collections.defaultdict(list)
        for g in gs: gbyseq[g['seqid']].append(g)
        for seq, gseq in gbyseq.items():
            cov=coverage_for_genes(calls_by.get(seq,[]), gseq)
            for g in gseq: g['_cov']=cov.get(g['_id'],0)
    for r in targ:
        gb=int(r['gene_bp']); cov=min(r['_cov'],gb)
        frac=cov/gb if gb>0 else 0.0
        present=r['ranger_present']=='1'
        score=float(r['ranger_nonS_support']) if present else 0.0
        ranger_called=int(present and score>=RANGER_THRESHOLD)
        rows.append((r['condition'],r['rep'],r['family'],r['copy_id'],r['positive'],r['_rf'],gb,f'{frac:.8f}',ranger_called))
out=Path(args.out); out.parent.mkdir(parents=True, exist_ok=True)
with open(out,'w') as o:
    o.write(TAB.join(['condition','rep','family','copy_id','positive','nrf','gene_bp','gdiff_coverage','ranger_called'])+NL)
    for r in rows: o.write(TAB.join(map(str,r))+NL)
print('rows',len(rows),'pos',sum(r[4]=='1' for r in rows),'neg',sum(r[4]=='0' for r in rows))
