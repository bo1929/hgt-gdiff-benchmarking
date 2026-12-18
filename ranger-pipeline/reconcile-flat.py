#!/usr/bin/env python3
"""Cell-parallel RANGER reconciliation: OptRoot -> Ranger-DTL x10 -> AggregateRanger."""
from __future__ import annotations
import argparse, concurrent.futures as cf, csv, re, subprocess, time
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

def prep_family(rep, family, species, max_roots, dest, res_dir, cost=(2, 3, 1)):
    rows, cells = [], []
    rf = res_dir/'resolutions'/f'{family}.txt'
    if not rf.is_file(): return cells, rows
    resolutions = [l.strip() for l in rf.read_text().splitlines() if l.strip()]
    for ri, rtree in enumerate(resolutions, 1):
        stem = f'{family}.res{ri}'
        inp = dest/f'{stem}.input.txt'
        roots_file = dest/f'{stem}.rootings.txt'
        inp.write_text(species + chr(10) + collapse(rtree) + chr(10))
        p = run([prog('OptRoot'), '-q', '-D',str(cost[0]),'-T',str(cost[1]),'-L',str(cost[2]),'--seed','1',
                 '-i',str(inp),'-o',str(roots_file)])
        if p.returncode != 0 or not roots_file.is_file():
            rows.append([family,ri,'-','rooting_failed','','','','','']); continue
        rootings = [l.strip() for l in roots_file.read_text().splitlines() if TREE.match(l.strip())]
        if not rootings:
            rows.append([family,ri,'-','no_rootings','','','','','']); continue
        if max_roots: rootings = rootings[:max_roots]
        for ki, rooted in enumerate(rootings, 1):
            rstem = f'{stem}.root{ki}'
            rinp = dest/f'{rstem}.input.txt'
            rinp.write_text(species + chr(10) + collapse(rooted) + chr(10))
            cells.append((family, ri, ki, rstem, len(rootings)))
    return cells, rows

def run_cell(dest, family, ri, ki, rstem, n_rootings, samples, seed, cost=(2, 3, 1)):
    t0 = time.perf_counter()
    for s in range(1, samples+1):
        out = dest/f'{rstem}.s{s}'
        p = run([prog('Ranger-DTL'), '-q', '-D',str(cost[0]),'-T',str(cost[1]),'-L',str(cost[2]),
                 '--seed',str(seed+s-1), '-i',str(dest/f'{rstem}.input.txt'),'-o',str(out)])
        if p.returncode != 0 or not out.is_file():
            return [family,ri,ki,'reconcile_failed','','','',str(n_rootings),''], time.perf_counter()-t0
    ag = dest/f'{rstem}.agg.txt'
    pa = run([prog('AggregateRanger'), f'{rstem}.s'], cwd=dest)
    if 'Aggregate reconciliation' not in pa.stdout:
        return [family,ri,ki,'aggregate_failed','','','',str(n_rootings),''], time.perf_counter()-t0
    ag.write_text(pa.stdout)
    cons = ''
    m = re.search(r'Percentage of events with (\d+)% consistency = ([0-9.]+)', pa.stdout)
    if m: cons = m.group(2)
    return [family,ri,ki,'ok','','','',str(n_rootings),cons], time.perf_counter()-t0

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--condition'); ap.add_argument('--rep')
    ap.add_argument('--workers', type=int, default=256)
    ap.add_argument('--max-rootings', type=int, default=64)
    ap.add_argument('--samples', type=int, default=10)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--force', action='store_true')
    ap.add_argument('--D', type=int, default=2, help='duplication cost')
    ap.add_argument('--T', type=int, default=3, help='transfer cost')
    ap.add_argument('--L', type=int, default=1, help='loss cost')
    ap.add_argument('--res-root', default=None,
                    help='optional root dir: <res-root>/<condition>/<rep>/resolutions,summary.tsv')
    ap.add_argument('--out-root', default=None,
                    help='optional root dir: <out-root>/<condition>/<rep>/summary.tsv')
    args = ap.parse_args()
    if args.condition:
        reps = []
        for cond in args.condition.split(','):
            reps.extend(p for p in (REPLICATES/cond).glob('*') if p.is_dir())
    else:
        reps = sorted(p for p in REPLICATES.glob('*/*') if p.is_dir())
    if args.rep: reps = [p for p in reps if p.name == args.rep]
    cost = (args.D, args.T, args.L)
    for rep in reps:
        res_base = Path(args.res_root)/rep.parent.name/rep.name if args.res_root else rep/RES
        out = Path(args.out_root)/rep.parent.name/rep.name if args.out_root else rep/OUT
        if (out/'summary.tsv').is_file() and not args.force:
            print(f'{rep.parent.name}/{rep.name}: complete, skipping', flush=True); continue
        dest = out/'reconciliations'; dest.mkdir(parents=True, exist_ok=True)
        species = plain_lengths((rep/'species/species_complete.nwk').read_text().strip())
        s = res_base/'summary.tsv'
        fams = [r['family'] for r in csv.DictReader(open(s),delimiter='\t') if r['status']=='ok']
        fams.sort(key=lambda x:int(x[3:]))
        rep_t0 = time.perf_counter()
        print(f'{rep.parent.name}/{rep.name}: {len(fams)} families', flush=True)
        cells, rows, fam_times = [], [], {}
        with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = {pool.submit(prep_family, rep, f, species, args.max_rootings, dest, res_base, cost): f for f in fams}
            for fut in cf.as_completed(futs):
                fam = futs[fut]; t0=time.perf_counter()
                cc, rr = fut.result(); cells.extend(cc); rows.extend(rr)
                fam_times[fam] = fam_times.get(fam,0.0) + time.perf_counter()-t0
        prep_sec = time.perf_counter()-rep_t0
        print(f'{rep.parent.name}/{rep.name}: {len(cells)} cells, {len(rows)} prep failures', flush=True)
        cell_rows, cell_times, cell_done = [], {}, 0
        with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
            futs = [pool.submit(run_cell, dest, *c, args.samples, args.seed, cost) for c in cells]
            for fut in cf.as_completed(futs):
                row, sec = fut.result(); cell_rows.append(row)
                fam_times[row[0]] = fam_times.get(row[0],0.0) + sec
                cell_times[(row[0],row[1],row[2])] = sec
                cell_done += 1
                if cell_done % 2000 == 0: print(f'{rep.parent.name}/{rep.name}: {cell_done}/{len(cells)} cells', flush=True)
        rows.extend(cell_rows)
        rows.sort(key=lambda r:(int(r[0][3:]),r[1],str(r[2])))
        with open(out/'summary.tsv','w',newline='') as fh:
            w=csv.writer(fh,delimiter='\t'); w.writerow(['family','resolution','rooting','status','cost','duptransloss','solutions','n_rootings','consistency']); w.writerows(rows)
        with open(out/'family-timing.tsv','w',newline='') as fh:
            w=csv.writer(fh,delimiter='\t'); w.writerow(['family','elapsed_s','cells'])
            for f in sorted(fam_times,key=lambda x:int(x[3:])):
                w.writerow([f,f'{fam_times[f]:.6f}',sum(1 for r in rows if r[0]==f)])
        with open(out/'cell-timing.tsv','w',newline='') as fh:
            w=csv.writer(fh,delimiter='\t'); w.writerow(['family','resolution','rooting','elapsed_s'])
            for k,v in sorted(cell_times.items(), key=lambda kv:(int(kv[0][0][3:]),kv[0][1],str(kv[0][2]))):
                w.writerow([k[0],k[1],k[2],f'{v:.6f}'])
        rep_sec = time.perf_counter()-rep_t0
        with open(out/'replicate-timing.tsv','w',newline='') as fh:
            w=csv.writer(fh,delimiter='\t'); w.writerow(['condition','rep','wall_s','prep_s','families','cells'])
            w.writerow([rep.parent.name,rep.name,f'{rep_sec:.6f}',f'{prep_sec:.6f}',len(fams),len(rows)])
        print(f'{rep.parent.name}/{rep.name}: {len(rows)} cells in {rep_sec:.1f}s', flush=True)

if __name__ == '__main__':
    main()
