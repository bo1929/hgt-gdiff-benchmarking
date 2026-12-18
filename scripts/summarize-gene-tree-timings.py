#!/usr/bin/env python3
from pathlib import Path
import csv
import re

ROOT = Path(__file__).resolve().parents[1]
CONFIG = "ranger-gene-trees__iqtree-gtrg-ufboot1000"
OUT = ROOT / "resource-use" / CONFIG

def parse_time(text):
    d = {}
    pats = {
        "user_s": r"User time \(seconds\):\s*([0-9.]+)",
        "sys_s": r"System time \(seconds\):\s*([0-9.]+)",
        "cpu_pct": r"Percent of CPU this job got:\s*([0-9]+)%",
        "max_rss_kb": r"Maximum resident set size \(kbytes\):\s*(\d+)",
        "exit_status": r"Exit status:\s*(\d+)",
    }
    for k, p in pats.items():
        ms = re.findall(p, text)
        if ms:
            m = ms[-1]
            d[k] = float(m) if k != "exit_status" else int(m)
    ms = re.findall(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*([0-9:.]+)", text)
    if ms:
        parts = ms[-1].split(":")
        d["elapsed_s"] = (int(parts[0]) * 60 + float(parts[1])) if len(parts) == 2 else (
            int(parts[0]) * 3600 + int(parts[1]) * 60 + float(parts[2]))
    return d

jobs = []
for log in sorted((ROOT / "replicates").glob(f"*/*/results/{CONFIG}/logs/fam*.log")):
    text = log.read_text(errors="replace")
    d = parse_time(text)
    p = log.relative_to(ROOT / "replicates").parts
    condition, rep = p[0], p[1]
    family = log.stem
    tree = log.parent.parent / "trees" / f"{family}.nwk"
    if text.startswith("reused tree:"):
        status = "reused"
    elif text.startswith("skipped:"):
        status = "skipped"
    elif tree.is_file() and tree.stat().st_size:
        status = "ok"
    else:
        status = "failed"
    jobs.append({
        "condition": condition, "rep": rep, "family": family,
        "status": status, "elapsed_s": d.get("elapsed_s", ""),
        "user_s": d.get("user_s", ""), "sys_s": d.get("sys_s", ""),
        "cpu_pct": d.get("cpu_pct", ""), "max_rss_kb": d.get("max_rss_kb", ""),
        "exit_status": d.get("exit_status", ""),
        "log": str(log.relative_to(ROOT)),
    })

with open(OUT / "per-job.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["condition","rep","family","status","elapsed_s",
                                        "user_s","sys_s","cpu_pct","max_rss_kb","exit_status","log"],
                       delimiter="\t")
    w.writeheader(); w.writerows(jobs)

from collections import defaultdict
groups = defaultdict(list)
for j in jobs:
    groups[(j["condition"], j["rep"])].append(j)

rows = []
for (condition, rep), js in sorted(groups.items()):
    ok = [j for j in js if j["status"] == "ok"]
    vals = lambda js, k: [float(j[k]) for j in js if j[k] != ""]
    rows.append({
        "condition": condition, "rep": rep, "jobs": len(js),
        "ok": len(ok), "skipped": sum(j["status"] == "skipped" for j in js),
        "failed": sum(j["status"] == "failed" for j in js),
        "sum_elapsed_s": round(sum(vals(ok, "elapsed_s")), 3),
        "sum_user_s": round(sum(vals(ok, "user_s")), 3),
        "sum_sys_s": round(sum(vals(ok, "sys_s")), 3),
        "mean_job_elapsed_s": round(sum(vals(ok, "elapsed_s")) / len(ok), 4) if ok else "",
        "max_job_elapsed_s": round(max(vals(ok, "elapsed_s")), 3) if ok else "",
        "mean_job_rss_kb": round(sum(vals(ok, "max_rss_kb")) / len(ok)) if ok else "",
        "max_job_rss_kb": max(vals(ok, "max_rss_kb")) if ok else "",
    })
with open(OUT / "summary.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(rows)

runner_text = (OUT / "runner-time-v.txt").read_text()
r = parse_time(runner_text)
with open(OUT / "overall.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(r.keys()), delimiter="\t")
    w.writeheader(); w.writerow(r)

print("jobs", len(jobs), "reps", len(rows))
print("status", {s: sum(j["status"] == s for j in jobs) for s in ("ok","skipped","failed","reused")})
print("runner", r)
