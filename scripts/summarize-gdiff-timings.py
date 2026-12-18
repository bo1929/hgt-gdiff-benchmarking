#!/usr/bin/env python3
from pathlib import Path
import re
import csv

ROOT = Path(__file__).resolve().parents[1]
TIMING = ROOT / "resource-use"

def parse_time_log(text):
    d = {}
    pats = {
        "user_s": r"User time \(seconds\):\s*([0-9.]+)",
        "sys_s": r"System time \(seconds\):\s*([0-9.]+)",
        "cpu_pct": r"Percent of CPU this job got:\s*([0-9]+)%",
        "max_rss_kb": r"Maximum resident set size \(kbytes\):\s*(\d+)",
        "exit_status": r"Exit status:\s*(\d+)",
    }
    for k, p in pats.items():
        m = re.search(p, text)
        if m:
            d[k] = float(m.group(1)) if k != "exit_status" else int(m.group(1))
    m = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*([0-9:.]+)", text)
    if m:
        parts = m.group(1).split(":")
        if len(parts) == 2:
            d["elapsed_s"] = int(parts[0]) * 60 + float(parts[1])
        else:
            d["elapsed_s"] = int(parts[0]) * 3600 + int(parts[1]) * 60 + float(parts[2])
    return d

timing_dirs = sorted(p for p in TIMING.glob("gdiff-detect__*") if p.is_dir())
CONFIGS = [p.name[len("gdiff-detect__"):] for p in timing_dirs]

jobs = []
for cfg in CONFIGS:
    base = ROOT / "replicates"
    for log in sorted(base.glob(f"*/*/results/gdiff-detect__{cfg}/logs/*__*.log")):
        text = log.read_text()
        d = parse_time_log(text)
        parts = log.relative_to(base).parts
        condition, rep = parts[0], parts[1]
        query, reference = log.stem.split("__", 1)
        jobs.append({
            "config": cfg, "condition": condition, "rep": rep,
            "query": query, "reference": reference,
            "elapsed_s": d.get("elapsed_s", ""),
            "user_s": d.get("user_s", ""), "sys_s": d.get("sys_s", ""),
            "cpu_pct": d.get("cpu_pct", ""), "max_rss_kb": d.get("max_rss_kb", ""),
            "exit_status": d.get("exit_status", ""),
            "log": str(log.relative_to(ROOT)),
        })

with open(TIMING / "per-job.tsv", "w", newline="") as fh:
    cols = ["config","condition","rep","query","reference","elapsed_s","user_s","sys_s","cpu_pct","max_rss_kb","exit_status","log"]
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader(); w.writerows(jobs)

rows = []
for cfg in CONFIGS:
    js = [j for j in jobs if j["config"] == cfg]
    runner_file = TIMING / f"gdiff-detect__{cfg}" / "runner-time-v.txt"
    r = parse_time_log(runner_file.read_text()) if runner_file.is_file() else {}
    vals = lambda k: [float(j[k]) for j in js if j[k] != ""]
    rows.append({
        "config": cfg, "jobs": len(js),
        "runner_wall_s": r.get("elapsed_s", ""),
        "runner_user_s": r.get("user_s", ""),
        "runner_sys_s": r.get("sys_s", ""),
        "sum_job_user_s": round(sum(vals("user_s")), 3),
        "sum_job_sys_s": round(sum(vals("sys_s")), 3),
        "sum_job_elapsed_s": round(sum(vals("elapsed_s")), 3),
        "mean_job_elapsed_s": round(sum(vals("elapsed_s")) / len(js), 4) if js else "",
        "max_job_elapsed_s": round(max(vals("elapsed_s")), 3) if js else "",
        "max_job_rss_kb": max(vals("max_rss_kb")) if js else "",
        "mean_job_rss_kb": round(sum(vals("max_rss_kb")) / len(js)) if js else "",
        "sum_job_rss_kb": sum(vals("max_rss_kb")) if js else "",
        "runner_max_rss_kb": r.get("max_rss_kb", ""),
    })
with open(TIMING / "summary.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(rows)
print("wrote", TIMING / "per-job.tsv", len(jobs), "jobs", len(rows), "configs")
for row in rows:
    print(row["config"], "jobs", row["jobs"], "wall", row["runner_wall_s"],
          "sum_user", row["sum_job_user_s"], "max_rss_kb", row["max_job_rss_kb"])
