#!/usr/bin/env python3
# =============================================================================
# 13_effect_size_filter.py — curate TimeSCape's dual-criterion calls into a
# confident candidate set using two DATA-DRIVEN, biologically interpretable
# floors, WITHOUT changing the original F-test / correlation calls.
#
#   1. Expression (detection) floor — PER-TIMEPOINT MAXIMUM: a gene is kept if
#      it is detected in >= DET of the cells AT ITS BEST ZT (not pooled across
#      ZTs, so a sharp phase-localized burst is not averaged away by the
#      timepoints where the gene is off).
#   2. Amplitude floor — |Amp| >= AMP on the log1p(CP10k) scale (a fold-change;
#      interpretable because TimeSCape fits directly on normalized expression).
#
# Also reports (not gated): log2 peak-trough fold-change, per-ZT-max detection,
# and a SPIKE RATIO (max-ZT mean / median-ZT mean) that flags phase-localized
# bursts even when the cosine fits the opposite phase poorly.
#
#   python3 13_effect_size_filter.py
# Writes, per dataset: *_confident_calls_curated.csv  (+ per-cell-type summary).
# =============================================================================
import os, csv, re, math, gzip
import numpy as np
from scipy.io import mmread
from scipy.sparse import csr_matrix

DET = 0.10   # detected in >= 10% of cells at the best ZT
AMP = 0.10   # |Amp| floor, log1p units (~1.22x peak-to-trough)
LN2 = math.log(2)

def safe(x):
    v = re.sub(r'[^A-Za-z0-9_]','_',str(x).strip()); v = re.sub(r'_+','_',v); return v.strip('_')
def num(x):
    try: return float(x)
    except: return float('nan')

def load_counts(idir):
    mgz, mraw = os.path.join(idir,"counts.mtx.gz"), os.path.join(idir,"counts.mtx")
    if os.path.exists(mgz) and os.path.getsize(mgz) > 0:
        with gzip.open(mgz,"rb") as fh: M = mmread(fh)
    else: M = mmread(mraw)
    return csr_matrix(M).tocsc()          # genes x cells

def per_celltype_stats(idir):
    """Return gene_index, and per cell-type: max-ZT detection + spike ratio arrays."""
    genes = [g.strip() for g in open(os.path.join(idir,"genes.txt"))]
    gi = {g:i for i,g in enumerate(genes)}
    cells = list(csv.DictReader(open(os.path.join(idir,"cells.csv"))))
    M = load_counts(idir)
    libsize = np.asarray(M.sum(axis=0)).ravel(); libsize[libsize==0] = 1
    from collections import defaultdict
    cols_by = defaultdict(list); zt_by = defaultdict(list)
    for j,c in enumerate(cells):
        k = safe(c["CellType"]); cols_by[k].append(j); zt_by[k].append(int(float(c["ZT_hour"])))
    maxdet = {}; spike = {}
    for k, cols in cols_by.items():
        cols = np.array(cols); zt = np.array(zt_by[k])
        sub = M[:, cols]
        md = np.zeros(len(genes)); ztmeans = []
        for z in sorted(set(zt.tolist())):
            cc = cols[zt==z]
            d = np.asarray((M[:,cc] > 0).sum(axis=1)).ravel() / len(cc)
            md = np.maximum(md, d)
            # normalized mean log1p(CP10k) per ZT
            Xz = M[:,cc].multiply(1.0/libsize[cc]).tocsc() * 1e4
            ztmeans.append(np.asarray(np.log1p(Xz).mean(axis=1)).ravel())
        md_pool = None
        ztm = np.vstack(ztmeans)                       # (nZT, ngenes)
        med = np.median(ztm, axis=0); mx = ztm.max(axis=0)
        with np.errstate(divide='ignore', invalid='ignore'):
            sp = np.where(med > 1e-9, mx/med, np.where(mx>0, np.inf, 1.0))
        maxdet[k] = md; spike[k] = sp
    return gi, maxdet, spike

for ds, idir in [("aorta_tempo","data/prepared/aorta_tempo_scexport"),
                 ("drosophila_braun","data/prepared/drosophila_braun_scexport")]:
    cf = f"results/{ds}/timescape/{ds}_confident_calls.csv"
    if not os.path.exists(cf): print("skip", ds); continue
    gi, maxdet, spike = per_celltype_stats(idir)
    rows = list(csv.DictReader(open(cf)))
    out = f"results/{ds}/timescape/{ds}_confident_calls_curated.csv"
    extra = ["det_maxZT","spike_ratio","log2_FC","passes_detection","passes_amplitude","passes_curation"]
    summ = {}
    with open(out,"w",newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0].keys())+extra); w.writeheader()
        for r in rows:
            k = safe(r["CellType"]); i = gi.get(r["Genes"])
            dmax = float(maxdet[k][i]) if (k in maxdet and i is not None) else 0.0
            sp   = float(spike[k][i])  if (k in spike  and i is not None) else 0.0
            a = abs(num(r.get("Amp","nan")))
            pd_, pa = int(dmax>=DET), int(a>=AMP)
            r["det_maxZT"]=round(dmax,4); r["spike_ratio"]=round(sp,3)
            r["log2_FC"]=round(2*a/LN2,4)
            r["passes_detection"]=pd_; r["passes_amplitude"]=pa; r["passes_curation"]=int(pd_ and pa)
            w.writerow(r)
            s = summ.setdefault(r["CellType"], [0,0,0]); s[0]+=1; s[1]+=pd_; s[2]+=(pd_ and pa)
    print(f"\n==== {ds}  (det_maxZT >= {DET:.0%} at best ZT, then |Amp| >= {AMP}) ====")
    print(f"{'CellType':15} {'raw':>6} {'detection':>9} {'+amplitude':>10}")
    T=[0,0,0]
    for ct in sorted(summ):
        s=summ[ct]; T=[T[i]+s[i] for i in range(3)]
        print(f"{ct[:15]:15} {s[0]:>6} {s[1]:>9} {s[2]:>10}")
    print(f"{'TOTAL':15} {T[0]:>6} {T[1]:>9} {T[2]:>10}")
    print(f"  wrote {out}")
