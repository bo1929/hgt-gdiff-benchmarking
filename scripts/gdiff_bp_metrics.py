#!/usr/bin/env python3
"""Base-pair weighted GDIFF coverage ROC at p_tail thresholds."""
from __future__ import annotations
import argparse, collections, math
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
REPLICATES=ROOT/'replicates'
TAB=chr(9)
CONFIGS=('k25-w29-h10-frac100-probes16',)

def read_tsv(path):
    lines=path.read_text().splitlines()
    if not lines: return []
    h=lines[0].split(TAB)
    return [dict(zip(h,l.split(TAB))) for l in lines[1:] if l.strip()]

def parse_calls(path):
    by=collections.defaultdict(list)
    if not path.is_file(): return by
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
            p=float(r['p_tail']); s=int(r['start']); e=int(r['end'])
        except Exception: continue
        if not math.isfinite(p): continue
        by[r['seq']].append((s,e,p))
    return by

def add_union(union,a,b):
    new=[]; inserted=False; ns,ne=a,b
    for s,e in union:
        if e < ns:
            new.append((s,e))
        elif ne < s:
            if not inserted: new.append((ns,ne)); inserted=True
            new.append((s,e))
        else:
            ns=min(ns,s); ne=max(ne,e)
    if not inserted: new.append((ns,ne))
    return new

def gene_events(calls, gs, ge):
    # calls: list (start,end,p)
    its=[]
    for s,e,p in calls:
        a=max(s,gs); b=min(e,ge)
        if a<=b: its.append((p,a,b))
    its.sort()
    union=[]; total=0; out=[]
    for p,a,b in its:
        union=add_union(union,a,b)
        nt=sum(e-s+1 for s,e in union)
        if nt>total:
            out.append((p,nt-total)); total=nt
    return out

def relaxed_events(evs, gene_bp, label, pos_full, neg_zero):
    if not evs or (pos_full is None and neg_zero is None): return evs
    cum=0; byp={}
    for p,delta in evs:
        cum += delta; byp[p]=cum
    out=[]; prev=0.0
    for p in sorted(byp):
        cov=byp[p]; frac=cov/gene_bp if gene_bp else 0.0
        eff=cov
        if label==1 and pos_full is not None and frac > pos_full: eff=gene_bp
        if label==0 and neg_zero is not None and frac < neg_zero: eff=0.0
        if eff>prev: out.append((p,eff-prev)); prev=eff
    return out

def read_truth(rep):
    path=rep/'results/ranger-gene-scores__true-st__iqtree-gtrg-ufboot1000/bp-gene-scores.tsv'
    return read_tsv(path)

def interp(pts, f):
    if not pts: return 0.0, True
    if f < pts[0][0]: return pts[0][1], False
    for (x0,y0),(x1,y1) in zip(pts,pts[1:]):
        if x0 <= f <= x1:
            return (y0 if x1==x0 else y0+(y1-y0)*(f-x0)/(x1-x0)), False
    return pts[-1][1], True

def pauc(pts, fmax):
    if fmax<=0 or not pts: return 0.0
    sub=[(x,y) for x,y in pts if x < fmax]
    sub.append((fmax,interp(pts,fmax)[0]))
    return sum((x1-x0)*(y0+y1)/2 for (x0,y0),(x1,y1) in zip(sub,sub[1:]))/fmax

def auc_obs(pts):
    if not pts: return 0.0
    if pts[0] != (0.0,0.0): pts=[(0.0,0.0)]+pts
    return sum((x1-x0)*(y0+y1)/2 for (x0,y0),(x1,y1) in zip(pts,pts[1:]))

def score_group(pos_delta, neg_delta, pos_total, neg_total):
    if pos_total<=0 or neg_total<=0: return [],None
    ps=sorted(set(pos_delta)|set(neg_delta))
    tp=fp=0; pts=[]; rows=[]
    # (0,0) baseline
    last=0.0
    for p in ps:
        tp += pos_delta.get(p,0); fp += neg_delta.get(p,0)
        tpr=tp/pos_total; fpr=fp/neg_total
        pts.append((fpr,tpr))
        rows.append((p,tp,fp,pos_total-tp,neg_total-fp,tpr,fpr,(tp/(tp+fp) if tp+fp else 0.0)))
    # points sorted by fpr for AUC/interp
    best={}
    for x,y in pts: best[x]=max(best.get(x,0.0),y)
    op=sorted(best.items())
    if not op or op[0][0]>0: op=[(0.0,0.0)]+op
    # do not force (1,1)
    max_tpr=max(y for x,y in op); max_fpr=max(x for x,y in op)
    auc=auc_obs(op)
    full=op+([(1.0,1.0)] if op[-1]!=(1.0,1.0) else [])
    auc_full=auc_obs(full)
    vals={}
    for f in (0.002,0.005,0.01,0.02,0.05):
        r,extra=interp(op,f); vals[f'recall_at_fpr_{f:g}']=r; vals[f'recall_at_fpr_{f:g}_extrap']=1 if extra else 0
    # precision at recall 0.5/0.7 from threshold points
    def prec_at_rec(r):
        cand=[x for x in rows if x[5]>=r]
        if not cand: return (rows[-1][7] if rows else 0.0), True
        # choose first threshold reaching recall; if exact grid, nearest point
        return max(x[7] for x in cand), False
    for r in (0.5,0.7):
        pr,extra=prec_at_rec(r); vals[f'precision_at_recall_{r:g}']=pr; vals[f'precision_at_recall_{r:g}_extrap']=1 if extra else 0
    vals.update({'auc_observed':auc,'auc_with_endpoint':auc_full,'pauc_0_1pct':pauc(op,0.01),'pauc_0_2pct':pauc(op,0.02),'max_tpr':max_tpr,'max_fpr':max_fpr,'n_thresholds':len(rows)})
    return rows,vals

def process_config(cfg, limit=0, tt_only=False, positive_side='both', pos_full=None, neg_zero=None):
    ev=collections.defaultdict(lambda: collections.Counter()) # (cond,scope,label)->Counter p->bp
    den=collections.Counter()
    config_dir='gdiff-detect__'+cfg
    reps=sorted(p for p in REPLICATES.glob('*/*') if p.is_dir())
    if limit: reps=reps[:limit]
    for rep in reps:
        cond=rep.parent.name
        truth=read_truth(rep)
        by_pair=collections.defaultdict(list)
        rows=[]
        for r in truth:
            if tt_only:
                lab = '1' if r.get('category') in ('T','Tx') else ('0' if r.get('category')=='S' else None)
                if lab is None: continue
                r['_label']=lab
            else:
                if r.get('positive') not in ('0','1'): continue
                r['_label']=r['positive']
            if r['_label']=='1' and positive_side!='both' and r.get('distance_change')!=positive_side: continue
            rows.append(r)
            by_pair[(r['owner'],r['corresponding'])].append(r)
        # denominators
        for rows in by_pair.values():
            for r in rows:
                lab=1 if r['_label']=='1' else 0
                bp=int(r['gene_bp'])
                for c in (cond,'ALL'):
                    for sc in (('target','all') if r['pair_type']=='target' else ('control','all')):
                        den[(c,sc,lab)]+=bp
        for (owner,corr), rows in by_pair.items():
            calls_by=parse_calls(rep/'results'/config_dir/f'{owner}__{corr}.tsv')
            # group by seq and sweep
            gb=collections.defaultdict(list)
            for r in rows: gb[r['seqid']].append(r)
            for seq, glist in gb.items():
                clist=sorted(calls_by.get(seq,[]), key=lambda x:(x[0],x[1]))
                glist=sorted(glist, key=lambda r:int(r['start']))
                ci=0; active=[]
                for g in glist:
                    gs=int(g['start']); ge=int(g['end'])
                    while ci<len(clist) and clist[ci][0] <= ge:
                        active.append(clist[ci]); ci+=1
                    active=[c for c in active if c[1] >= gs]
                    overlap=[c for c in active if c[0] <= ge]
                    evs=gene_events(overlap,gs,ge) if overlap else []
                    if not evs: continue
                    lab=1 if g['_label']=='1' else 0
                    evs=relaxed_events(evs, int(g['gene_bp']), lab, pos_full, neg_zero)
                    for p,delta in evs:
                        for c in (cond,'ALL'):
                            for sc in (('target','all') if g['pair_type']=='target' else ('control','all')):
                                ev[(c,sc,lab)][p]+=delta
    metrics=[]; points=[]
    keys=sorted(set((k[0],k[2]) for k in den) | set((k[0],k[2]) for k in ev))
    conds=sorted({k[0] for k in keys})
    for c in conds:
        for sc in ('target','all'):
            pt=den.get((c,sc,1),0); nt=den.get((c,sc,0),0)
            pd=ev.get((c,sc,1),collections.Counter()); nd=ev.get((c,sc,0),collections.Counter())
            rows,vals=score_group(pd,nd,pt,nt)
            if vals is None: continue
            metrics.append([cfg,c,sc,pt,nt,vals])
            for p,tp,fp,fn,tn,tpr,fpr,prec in rows:
                points.append([cfg,c,sc,p,tp,fp,fn,tn,tpr,fpr,prec])
    return metrics,points

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--config'); ap.add_argument('--limit',type=int,default=0)
    ap.add_argument('--tt-only',action='store_true'); ap.add_argument('--positive-side',choices=('both','low','high'),default='both'); ap.add_argument('--outdir',default='results/gdiff-roc')
    ap.add_argument('--relaxed',action='store_true',help='promote/suppress near-boundary genes; defaults 0.5 and 0.33')
    ap.add_argument('--pos-full',type=float,default=None,help='positive gene coverage fraction > this => all positive')
    ap.add_argument('--neg-zero',type=float,default=None,help='negative gene coverage fraction < this => all negative')
    args=ap.parse_args()
    if args.relaxed:
        if args.pos_full is None: args.pos_full=0.5
        if args.neg_zero is None: args.neg_zero=0.33
    configs=(args.config,) if args.config else CONFIGS
    outdir=ROOT/args.outdir; outdir.mkdir(parents=True,exist_ok=True)
    allmetrics=[]; allpoints=[]
    for cfg in configs:
        print('===',cfg,flush=True)
        m,p=process_config(cfg,args.limit,args.tt_only,args.positive_side,args.pos_full,args.neg_zero)
        allmetrics.extend(m); allpoints.extend(p)
        print(cfg,'groups',len(m),'points',len(p),flush=True)
    header=['config','condition','scope','pos_bp','neg_bp','n_thresholds','auc_observed','auc_with_endpoint','pauc_0_1pct','pauc_0_2pct','max_tpr','max_fpr','recall_at_fpr_0.002','recall_at_fpr_0.002_extrap','recall_at_fpr_0.005','recall_at_fpr_0.005_extrap','recall_at_fpr_0.01','recall_at_fpr_0.01_extrap','recall_at_fpr_0.02','recall_at_fpr_0.02_extrap','recall_at_fpr_0.05','recall_at_fpr_0.05_extrap','precision_at_recall_0.5','precision_at_recall_0.5_extrap','precision_at_recall_0.7','precision_at_recall_0.7_extrap']
    with open(outdir/'metrics.tsv','w') as fh:
        fh.write(TAB.join(header)+chr(10))
        for cfg,c,sc,pt,nt,v in allmetrics:
            fh.write(TAB.join(map(str,[cfg,c,sc,pt,nt,v.get('n_thresholds'),v.get('auc_observed'),v.get('auc_with_endpoint'),v.get('pauc_0_1pct'),v.get('pauc_0_2pct'),v.get('max_tpr'),v.get('max_fpr'),*(v.get(k) for k in header[12:])]))+chr(10))
    with open(outdir/'points.tsv','w') as fh:
        fh.write(TAB.join(['config','condition','scope','threshold','tp_bp','fp_bp','fn_bp','tn_bp','tpr','fpr','precision'])+chr(10))
        for row in allpoints: fh.write(TAB.join(map(str,row))+chr(10))
    print('wrote',outdir,flush=True)

if __name__=='__main__': main()
