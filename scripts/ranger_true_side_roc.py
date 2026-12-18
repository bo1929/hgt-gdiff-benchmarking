#!/usr/bin/env python3
"""RANGER ROC curves for both sides and true low side."""
from __future__ import annotations
import argparse, collections, csv, math
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
TAB=chr(9); NL=chr(10)
FILES={'bp':ROOT/'results/ranger-gene-scores/bp-gene-scores.tsv','gene':ROOT/'results/ranger-gene-scores/gene-scores.tsv'}

def interp(pts,f):
    if not pts: return 0.0,True
    if f < pts[0][0]: return pts[0][1],False
    for (x0,y0),(x1,y1) in zip(pts,pts[1:]):
        if x0 <= f <= x1:
            return (y0 if x1==x0 else y0+(y1-y0)*(f-x0)/(x1-x0)),False
    return pts[-1][1],True

def pauc(pts,fmax):
    if fmax<=0 or not pts: return 0.0
    sub=[(x,y) for x,y in pts if x < fmax]
    sub.append((fmax,interp(pts,fmax)[0]))
    return sum((x1-x0)*(y0+y1)/2 for (x0,y0),(x1,y1) in zip(sub,sub[1:]))/fmax

def auc(pts):
    return sum((x1-x0)*(y0+y1)/2 for (x0,y0),(x1,y1) in zip(pts,pts[1:]))

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--outdir',default='results/ranger-gene-scores/roc-true-side')
    ap.add_argument('--bp-file', default=None, help='explicit target bp-gene-scores TSV (bp ROC only)')
    args=ap.parse_args()
    files = {'bp': Path(args.bp_file)} if args.bp_file else FILES
    outdir=ROOT/args.outdir; outdir.mkdir(parents=True,exist_ok=True)
    metrics=[]; points=[]
    for unit,path in files.items():
        acc=collections.defaultdict(collections.Counter)
        for r in csv.DictReader(open(path),delimiter=TAB):
            if r.get('pair_type')!='target': continue
            pos=r.get('positive')
            if pos not in ('0','1'): continue
            try:
                score=float(r['ranger_nonS_support']) if r.get('ranger_present')=='1' else 0.0
            except Exception:
                score=0.0
            w=int(r['gene_bp']) if unit=='bp' else 1
            cond=r['condition']; d=r.get('distance_change','')
            if pos=='1':
                sides=['both'] + (['low'] if d=='low' else [])
            else:
                sides=['both','low']
            for side in sides:
                for c in (cond,'ALL'):
                    acc[(c,side,1 if pos=='1' else 0)][score]+=w
        keys=sorted({(c,s) for (c,s,l) in acc})
        for c,side in keys:
            pos=acc.get((c,side,1),collections.Counter()); neg=acc.get((c,side,0),collections.Counter())
            P=sum(pos.values()); N=sum(neg.values())
            if P<=0 or N<=0: continue
            scores=sorted(set(pos)|set(neg), reverse=True)
            tp=fp=0; raw=[(0.0,0.0,0.0)]
            for s in scores:
                tp+=pos.get(s,0); fp+=neg.get(s,0)
                raw.append((fp/N,tp/P,s))
            # add endpoint if not already (1,1)
            if raw[-1][0] < 1.0 or raw[-1][1] < 1.0:
                raw.append((1.0,1.0,float('-inf')))
            pts=[(x,y) for x,y,s in raw]
            a=auc(pts); max_tpr=max(y for x,y in pts); max_fpr=max(x for x,y in pts)
            vals={'auc':a,'tpr_at_fpr_1pct':interp(pts,0.01)[0],'tpr_at_fpr_2pct':interp(pts,0.02)[0],'pauc_0_1pct':pauc(pts,0.01),'pauc_0_2pct':pauc(pts,0.02),'max_tpr':max_tpr,'max_fpr':max_fpr,'n_thresholds':len(raw)}
            metrics.append([unit,c,'target',side,P,N,vals])
            for x,y,s in raw:
                points.append([unit,c,'target',side,s,x,y])
    header=['unit','condition','scope','side','pos_weight','neg_weight','auc','tpr_at_fpr_1pct','tpr_at_fpr_2pct','pauc_0_1pct','pauc_0_2pct','max_tpr','max_fpr','n_thresholds']
    with open(outdir/'metrics.tsv','w') as fh:
        fh.write(TAB.join(header)+NL)
        for unit,c,scope,side,P,N,v in metrics:
            fh.write(TAB.join(map(str,[unit,c,scope,side,P,N,v['auc'],v['tpr_at_fpr_1pct'],v['tpr_at_fpr_2pct'],v['pauc_0_1pct'],v['pauc_0_2pct'],v['max_tpr'],v['max_fpr'],v['n_thresholds']]))+NL)
    with open(outdir/'points.tsv','w') as fh:
        fh.write(TAB.join(['unit','condition','scope','side','threshold','fpr','tpr'])+NL)
        for row in points: fh.write(TAB.join(map(str,row))+NL)
    print('wrote',outdir,'metrics',len(metrics),'points',len(points))
if __name__=='__main__': main()
