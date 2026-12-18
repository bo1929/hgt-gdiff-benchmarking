#!/usr/bin/env python3
from pathlib import Path
import csv
ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "resource-use" / "ranger-gene-trees__iqtree-gtrg-ufboot1000"
jobs = list(csv.DictReader(open(R / "per-job.tsv"), delimiter="\t"))
phases = [
    ("core", 16, 24, 10062.0, "2:47:42", lambda r: r["condition"].startswith("core_")),
    ("other", 128, 26, 2760.09, "46:00.09", lambda r: not r["condition"].startswith("core_")),
]
def vals(rs, k):
    return [float(r[k]) for r in rs if r[k]]
rows = []
for name, workers, reps, wall, hms, pred in phases:
    rs = [r for r in jobs if pred(r)]
    rows.append({
        "phase": name, "workers": workers, "replicates": reps,
        "jobs": len(rs), "ok": sum(r["status"] == "ok" for r in rs),
        "skipped": sum(r["status"] == "skipped" for r in rs),
        "failed": sum(r["status"] == "failed" for r in rs),
        "wall_s": wall, "wall_hms": hms,
        "sum_job_elapsed_s": round(sum(vals(rs, "elapsed_s")), 2),
        "sum_job_user_s": round(sum(vals(rs, "user_s")), 2),
        "sum_job_sys_s": round(sum(vals(rs, "sys_s")), 2),
    })
rows.append({
    "phase": "total", "workers": "", "replicates": 50,
    "jobs": len(jobs), "ok": sum(r["status"] == "ok" for r in jobs),
    "skipped": sum(r["status"] == "skipped" for r in jobs),
    "failed": sum(r["status"] == "failed" for r in jobs),
    "wall_s": 12822.09, "wall_hms": "3:33:42.09",
    "sum_job_elapsed_s": round(sum(vals(jobs, "elapsed_s")), 2),
    "sum_job_user_s": round(sum(vals(jobs, "user_s")), 2),
    "sum_job_sys_s": round(sum(vals(jobs, "sys_s")), 2),
})
with open(R / "combined-summary.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(rows)
for row in rows:
    print(row)
