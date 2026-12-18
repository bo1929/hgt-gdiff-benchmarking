#!/usr/bin/env python3
from __future__ import annotations
import argparse, math, os
from pathlib import Path

TAB=chr(9); NL=chr(10); REL=1e-6; ABS=1e-9
def side(dg,dsp):
    if dg in ('NA','') or dsp in ('NA',''): return 'NA'
    g=float(dg); s=float(dsp)
    if math.isclose(g,s,rel_tol=REL,abs_tol=ABS): return 'equal'
    return 'low' if g < s else 'high'

def process(path, out):
    tmp=out+'.tmp'
    header=None
    with open(path) as fh, open(tmp,'w') as oh:
        for i,line in enumerate(fh):
            line=line.rstrip(NL)
            if not line: continue
            f=line.split(TAB)
            if header is None:
                header=f
                try:
                    ig=header.index('d_gene'); isp=header.index('d_species')
                except ValueError:
                    oh.write(line+NL); continue
                oh.write(TAB.join(header+['distance_change'])+NL)
                continue
            dg=f[ig] if ig < len(f) else 'NA'
            dsp=f[isp] if isp < len(f) else 'NA'
            oh.write(TAB.join(f+[side(dg,dsp)])+NL)
    os.replace(tmp,out)

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('paths',nargs='+')
    a=ap.parse_args()
    for p in a.paths:
        process(p,p)
    print('done',len(a.paths))
