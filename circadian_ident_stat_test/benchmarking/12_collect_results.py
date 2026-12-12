#!/usr/bin/env python3
# =============================================================================
# 12_collect_results.py — consolidate every benchmark number into one table.
# Reads the finished result CSVs and writes results/MASTER_RESULTS.csv (tidy,
# one row per dataset x cell type x method) plus results/MASTER_RESULTS_wide.csv
# (one row per dataset x cell type). Re-run any time after re-running a step.
#   python3 12_collect_results.py
# =============================================================================
import os, csv, re, glob
from collections import defaultdict

R = "results"
def safe(x):
    v = re.sub(r'[^A-Za-z0-9_]', '_', str(x).strip()); v = re.sub(r'_+', '_', v)
    return v.strip('_')
def rd(p):
    return list(csv.DictReader(open(p, newline=''))) if os.path.exists(p) else []
def fnum(x):
    try: return float(x)
    except: return None

# (dataset, ct_key) -> record
rec = defaultdict(lambda: {})
ctname = {}  # ct_key -> display name

# ---- timing_summary: TimeSCape + MetaCycle calls & wall-clock (common gene set) ----
for r in rd(f"{R}/timing_summary.csv"):
    ds, ct, meth = r["dataset"], r["CellType"], r["method"]
    k = (ds, safe(ct)); ctname[safe(ct)] = ct
    rec[k]["dataset"], rec[k]["CellType"] = ds, ct
    rec[k]["n_cells"] = r.get("n_samples") if meth.startswith("TimeSCape") else rec[k].get("n_cells")
    rec[k]["n_genes_common"] = r.get("n_genes")
    tag = {"TimeSCape (sc)":"TS", "MetaCycle (Mean ZT)":"MC_MeanZT",
           "MetaCycle (PB 20c)":"MC_PB20", "MetaCycle (PB 50c)":"MC_PB50"}.get(meth)
    if tag:
        rec[k][f"{tag}_calls"] = r.get("n_hits")
        rec[k][f"{tag}_time_s"] = r.get("total_s")

# ---- TimeSCape FULL confident calls (04 output, full gene set) ----
for ds in ("aorta_tempo","drosophila_braun"):
    cf = f"{R}/{ds}/timescape/{ds}_confident_calls.csv"
    cnt = defaultdict(int)
    for r in rd(cf): cnt[safe(r.get("CellType",""))]+=1
    for ctk,n in cnt.items():
        rec[(ds,ctk)].setdefault("dataset",ds); rec[(ds,ctk)].setdefault("CellType",ctname.get(ctk,ctk))
        rec[(ds,ctk)]["TS_calls_full"]=n

# ---- scRITMO ----
for ds in ("aorta_tempo","drosophila_braun"):
    for r in rd(f"{R}/{ds}/scritmo/scritmo_vs_timescape_summary.csv"):
        k=(ds,safe(r["CellType"]))
        rec[k].setdefault("dataset",ds); rec[k].setdefault("CellType",r["CellType"])
        rec[k]["scRITMO_calls"]=r.get("scritmo_calls")
        rec[k]["scRITMO_clock_recall"]=r.get("scritmo_clock_recall")
        rec[k]["scRITMO_jaccard_vs_TS"]=r.get("jaccard")

# ---- Braun (fly) ----
for r in rd(f"{R}/drosophila_braun/braun/braun_vs_timescape_summary.csv"):
    k=("drosophila_braun",safe(r["CellType"]))
    rec[k].setdefault("dataset","drosophila_braun"); rec[k].setdefault("CellType",r["CellType"])
    rec[k]["Braun_calls"]=r.get("braun_calls")
    rec[k]["Braun_jaccard_vs_TS"]=r.get("jaccard")

# ---- write wide ----
cols=["dataset","CellType","n_cells","n_genes_common","TS_calls","TS_calls_full","TS_time_s",
      "MC_MeanZT_calls","MC_MeanZT_time_s","MC_PB20_calls","MC_PB20_time_s",
      "MC_PB50_calls","MC_PB50_time_s","scRITMO_calls","scRITMO_clock_recall",
      "scRITMO_jaccard_vs_TS","Braun_calls","Braun_jaccard_vs_TS"]
rows=sorted(rec.values(), key=lambda d:(d.get("dataset",""), d.get("CellType","")))
with open(f"{R}/MASTER_RESULTS_wide.csv","w",newline='') as f:
    w=csv.DictWriter(f,fieldnames=cols); w.writeheader()
    for d in rows: w.writerow({c:d.get(c,"") for c in cols})
print(f"wrote {R}/MASTER_RESULTS_wide.csv  ({len(rows)} cell types)")
# compact console view
print(f"\n{'dataset':16} {'CellType':14} {'cells':>6} {'TS':>6} {'TS_t':>6} {'MC20':>5} {'MC20_t':>7} {'scR':>6} {'scR_jac':>7} {'Brn_jac':>7}")
for d in rows:
    print(f"{d.get('dataset',''):16} {str(d.get('CellType',''))[:14]:14} {str(d.get('n_cells','')):>6} "
          f"{str(d.get('TS_calls','')):>6} {str(d.get('TS_time_s','')):>6} {str(d.get('MC_PB20_calls','')):>5} "
          f"{str(d.get('MC_PB20_time_s','')):>7} {str(d.get('scRITMO_calls','')):>6} "
          f"{str(d.get('scRITMO_jaccard_vs_TS','')):>7} {str(d.get('Braun_jaccard_vs_TS','')):>7}")
