#!/usr/bin/env python3
"""RANGER reconciliation stage for true-st: OptRoot -> Ranger-DTL x10 -> AggregateRanger."""
from __future__ import annotations
import argparse, concurrent.futures as cf, csv, re, subprocess, tempfile, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPLICATES = ROOT/'replicates'
GENE = 'results/ranger-gene-trees__iqtree-gtrg-ufboot1000'
RES = 'results/ranger-optresolutions__true-st__iqtree-gtrg-ufboot1000'
OUT = 'results/ranger-reconciliations__true-st__iqtree-gtrg-ufboot1000'
PROG = ROOT/'archive/2026-12-07-cleanup/diagnostics/top-level/ranger-test/official/Linux'
COPY = re.compile(r'(n\d+)_g\d+')
SUPPORT = re.compile(r'\)[0-9.]+(?=[:),;])')
LENGTH = re.compile(r':([0-9.eE+-]+)')
TREE = re.compile(r'^\(')

def prog(name):
    for sub in ('CorePrograms','SupplementaryPrograms'):
        p = PROG/sub/(name+'.linux')
        if p.is_file(): return str(p)
    raise RuntimeError(name)

def plain_lengths(text):
    return LENGTH.sub(lambda m: ':' + format(float(m.group(1)), '.10f'), text)

def collapse(text):
    text = COPY.sub(r'\1', text)
    text = SUPPORT.sub(')', text)
    return plain_lengths(text)

def run(cmd, cwd=None):
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)

def reconcile_family(rep, family, species, max_roots, samples, seed, dest):
    rows = []
    rf = rep/RES/'resolutions'/f'{family}.txt'
    if not rf.is_file(): return rows
    resolutions = [l.strip() for l in rf.read_text().splitlines() if l.strip()]
    for ri, rtree in enumerate(resolutions, 1):
        stem = f'{family}.res{ri}'
        inp = dest/f'{stem}.input.txt'
        roots_file = dest/f'{stem}.rootings.txt'
        inp.write_text(species + '\n' + collapse(rtree) + '\n')
        p = run([prog('OptRoot'), '-q', '-D','2','-T','3','-L','1','--seed',str(seed),
                 '-i',str(inp),'-o',str(roots_file)])
        if p.returncode != 0 or not roots_file.is_file():
            rows.append([family,ri,'-', 'rooting_failed', '', '', '', '', '']); continue
        rootings = [l.strip() for l in roots_file.read_text().splitlines() if TREE.match(l.strip())]
        if not rootings:
            rows.append([family,ri,'-', 'no_rootings', '', '', '', '', '']); continue
        if max_roots: rootings = rootings[:max_roots]
        for ki, rooted in enumerate(rootings, 1):
            rstem = f'{stem}.root{ki}'
            rinp = dest/f'{rstem}.input.txt'
            rinp.write_text(species + '\n' + collapse(rooted) + '\n')
            ok = True
            for s in range(1, samples+1):
                out = dest/f'{rstem}.s{s}'
                p = run([prog('Ranger-DTL'), '-q', '-D','2','-T','3','-L','1',
                         '--seed',str(seed+s-1), '-i',str(rinp),'-o',str(out)])
                if p.returncode != 0 or not out.is_file():
                    ok = False; status = 'reconcile_failed'; break
            if not ok:
                rows.append([family,ri,ki,status, '', '', '', str(len(rootings)), '']); continue
            ag = dest/f'{rstem}.agg.txt'
            pa = run([prog('AggregateRanger'), f'{rstem}.s'], cwd=dest)
            if 'Aggregate reconciliation' in pa.stdout:
                ag.write_text(pa.stdout)
                cons = ''
                m = re.search(r'Percentage of events with (\d+)% consistency = ([0-9.]+)', pa.stdout)
                if m: cons = m.group(2)
                rows.append([family,ri,ki,'ok', '', '', '', str(len(rootings)), cons])
            else:
                rows.append([family,ri,ki,'aggregate_failed','', '', '', str(len(rootings)), ''])
    return rows

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--condition'); ap.add_argument('--rep')
    ap.add_argument('--workers', type=int, default=128)
    ap.add_argument('--max-rootings', type=int, default=64)
    ap.add_argument('--samples', type=int, default=10)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--only', default=''); ap.add_argument('--limit', type=int, default=0)
    ap.add_argument('--force', action='store_true')
    args = ap.parse_args()
    root = REPLICATES
    reps = sorted(p for p in (root/args.condition).glob('*') if p.is_dir()) if args.condition else sorted(p for p in root.glob('*/*') if p.is_dir())
    if args.rep: reps = [p for p in reps if p.name == args.rep]
    wanted = {f'fam{x.strip()}' for x in args.only.split(',') if x.strip()}
    for rep in reps:
        out = rep/OUT
        if (out/'summary.tsv').is_file() and not args.force:
            print(f'{rep.parent.name}/{rep.name}: complete, skipping', flush=True)
            continue
        dest = out/'reconciliations'; dest.mkdir(parents=True, exist_ok=True)
        species = plain_lengths((rep/'species/species_complete.nwk').read_text().strip())
        # resolved families only
        fams = []
        for s in [rep/RES/'summary.tsv']:
            if s.is_file():
                fams = [r['family'] for r in csv.DictReader(open(s),delimiter='\t') if r['status']=='ok']
        fams = sorted(fams, key=lambda x:int(x[3:]))
        if wanted: fams = [f for f in fams if f in wanted]
        if args.limit: fams = fams[:args.limit]
        print(f'{rep.parent.name}/{rep.name}: {len(fams)} families', flush=True)
        rows = []
        timings = []
        def timed(f):
            t0 = time.perf_counter()
            rr = reconcile_family(rep, f, species, args.max_rootings, args.samples, args.seed, dest)
            return f, rr, time.perf_counter() - t0
        rep_t0 = time.perf_counter()
        with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = [pool.submit(timed, f) for f in fams]
            for fut in cf.as_completed(futs):
                fam, rr, sec = fut.result()
                rows.extend(rr); timings.append([fam, f'{sec:.6f}', len(rr)])
        rep_sec = time.perf_counter() - rep_t0
        rows.sort(key=lambda r:(int(r[0][3:]),r[1],str(r[2])))
        timings.sort(key=lambda r:int(r[0][3:]))
        with open(out/'summary.tsv','w',newline='') as fh:
            w=csv.writer(fh,delimiter='\t'); w.writerow(['family','resolution','rooting','status','cost','duptransloss','solutions','n_rootings','consistency']); w.writerows(rows)
        with open(out/'family-timing.tsv','w',newline='') as fh:
            w=csv.writer(fh,delimiter='\t'); w.writerow(['family','elapsed_s','cells']); w.writerows(timings)
        with open(out/'replicate-timing.tsv','w',newline='') as fh:
            w=csv.writer(fh,delimiter='\t'); w.writerow(['condition','rep','wall_s','families','cells'])
            w.writerow([rep.parent.name, rep.name, f'{rep_sec:.6f}', len(fams), len(rows)])
        print(f'{rep.parent.name}/{rep.name}: {len(rows)} cells in {rep_sec:.1f}s', flush=True)

if __name__ == '__main__':
    main()
