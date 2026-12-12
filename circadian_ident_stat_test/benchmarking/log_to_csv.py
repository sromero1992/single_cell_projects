#!/usr/bin/env python3
# Parse scaling_rss.py stdout lines into results/scaling_combined.csv
# Usage:  python log_to_csv.py <logfile>   (or pipe log on stdin)
import sys, re, os, csv
txt = open(sys.argv[1]).read() if len(sys.argv) > 1 else sys.stdin.read()
pat = re.compile(
    r'(TimeSCape|scRITMO|MetaCycle)\s+(cells|genes|cores)\s+'
    r'cells=\s*(\d+)\s+genes=\s*(\d+)\s+cores=\s*(\d+)\s+rep=(\d+)\s+'
    r'([\d.]+)s\s+(\d+)\s*MB', re.I)
rows = [m.groups() for m in pat.finditer(txt)]
os.makedirs("results", exist_ok=True)
out = "results/scaling_combined.csv"
with open(out, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["method","sweep","n_cells","n_genes","cores","rep","sec","peak_rss_mb"])
    for g in rows:
        w.writerow([g[0], g[1].lower(), g[2], g[3], g[4], g[5], g[6], g[7]])
print(f"parsed {len(rows)} rows -> {out}")
