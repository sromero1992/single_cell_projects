#!/usr/bin/env python3
# =============================================================================
# 11b_scritmo_scaling.py  —  controlled TIME + PEAK-MEMORY scaling of scRITMO's
# harmonic NB-GLM rhythm detector (scritmo.glm.glm_gene_fit), matching
# 05c_scaling_benchmark.R so TimeSCape and scRITMO can be compared core-to-core.
#
# Sweeps (one real cell type, subsampled):
#   sweep = "cells"  : vary #cells, gene set fixed   (n_jobs=1; in-process RSS)
#   sweep = "genes"  : vary #genes, #cells fixed      (n_jobs=1; in-process RSS)
#   sweep = "cores"  : vary n_jobs, cells+genes fixed (parallel speed-up; mem NA)
#
# Run in the scRITMO conda env, from codes/benchmarking:
#   conda activate scritmo-env
#   python3 11b_scritmo_scaling.py [dataset_id] [cell_type]
# Defaults: aorta_tempo / largest cell type.
#
# Output (unified schema, same columns as scaling_timescape.csv):
#   results/scaling_scritmo.csv  method,sweep,n_cells,n_genes,cores,rep,sec,peak_mb
# Memory = peak process RSS (MB) during the fit, sampled in a background thread
# (psutil; falls back to tracemalloc). Measured at n_jobs=1 so it is in-process.
# NOTE: Python peak RSS and R peak heap are different metrics; compare the
# SHAPE of each method's own curve, and absolute values within a method.
# =============================================================================
import os, sys, gzip, re, time, threading, csv
import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scRITMO", "src"))
if REPO not in sys.path:
    sys.path.insert(0, REPO)
import anndata as ad
from scipy.io import mmread
from scipy.sparse import csr_matrix
from scritmo.glm import glm_gene_fit

PREP, RESULTS = "data/prepared", "results"
MIN_FRAC, TWO_PI = 0.05, 2.0 * np.pi
REPS = 3
CELL_GRID = [250, 500, 1000, 2000, 4000, 8000, 16000]
GENE_GRID = [500, 1000, 2000, 4000, 8000]
CELLS_FOR_GENE_SWEEP = 3000
MAXCORES = os.cpu_count() or 1
CORE_GRID = sorted({c for c in (1, 2, 4, 8, MAXCORES) if c <= MAXCORES})
SEED = 1
rng = np.random.default_rng(SEED)

# ---- peak-RSS sampler ------------------------------------------------------
class MemPeak:
    def __init__(self):
        try:
            import psutil
            self.p = psutil.Process(); self.ok = True
        except Exception:
            self.ok = False
        self.peak = 0; self._stop = False
    def _run(self):
        while not self._stop:
            try: self.peak = max(self.peak, self.p.memory_info().rss)
            except Exception: pass
            time.sleep(0.02)
    def __enter__(self):
        if self.ok:
            self._t = threading.Thread(target=self._run, daemon=True); self._t.start()
        else:
            import tracemalloc; tracemalloc.start()
        return self
    def __exit__(self, *a):
        if self.ok:
            self._stop = True; self._t.join(timeout=1.0)
            self.mb = self.peak / 1e6
        else:
            import tracemalloc
            self.mb = tracemalloc.get_traced_memory()[1] / 1e6; tracemalloc.stop()

def load_scexport(idir):
    mgz, mraw = os.path.join(idir, "counts.mtx.gz"), os.path.join(idir, "counts.mtx")
    if os.path.exists(mgz) and os.path.getsize(mgz) > 0:
        with gzip.open(mgz, "rb") as fh: M = mmread(fh)
    else:
        M = mmread(mraw)
    genes = np.asarray([l.strip() for l in open(os.path.join(idir, "genes.txt"))])
    cells = pd.read_csv(os.path.join(idir, "cells.csv"))
    X = csr_matrix(M).T.tocsr()                    # cells x genes
    return X, genes, cells

def strat_cells(zt, n):
    idx = []
    for z in np.unique(zt):
        zi = np.where(zt == z)[0]
        take = min(len(zi), max(1, round(n * len(zi) / len(zt))))
        idx.extend(rng.choice(zi, size=take, replace=False).tolist())
    return np.array(sorted(idx))

def fit_once(Xsub, genes_sub, zt_sub, n_jobs):
    counts_full = np.asarray(Xsub.sum(axis=1)).ravel().astype(np.float64)
    adata = ad.AnnData(X=Xsub.astype(np.float64)); adata.var_names = list(genes_sub)
    phases = zt_sub * TWO_PI / 24.0
    t0 = time.time()
    _ = glm_gene_fit(adata, phases, counts=counts_full, layer=None,
                     fixed_disp=0.1, fit_disp=False, noise_model="nb",
                     outlier_threshold=98.0, n_harmonics=1, disp_mom=False,
                     n_jobs=n_jobs, show_warnings=False)
    return time.time() - t0

def main():
    dataset = sys.argv[1] if len(sys.argv) > 1 else "aorta_tempo"
    ctsel   = sys.argv[2] if len(sys.argv) > 2 else None
    idir = os.path.join(PREP, dataset + "_scexport")
    if not os.path.isdir(idir):
        sys.exit(f"{idir} not found (run prep_aorta_h5ad.py / export_sce_to_mtx.R first)")
    X, genes, cells = load_scexport(idir)
    if ctsel is None:
        ctsel = cells["CellType"].value_counts().idxmax()
    sel = (cells["CellType"] == ctsel).values
    zt  = cells.loc[sel, "ZT_hour"].to_numpy(float)
    Xct = X[sel, :]
    det = np.asarray((Xct > 0).sum(axis=0)).ravel()
    keep = det >= max(10, MIN_FRAC * Xct.shape[0])
    Xct, gkeep = Xct[:, keep], genes[keep]
    NC, NG = Xct.shape[0], Xct.shape[1]
    print(f"scRITMO scaling: {dataset}/{ctsel}  {NC} cells x {NG} genes  cores:{CORE_GRID}")

    rows = []
    def emit(sweep, nc, ng, cores, rep, sec, mb):
        rows.append(["scRITMO", sweep, nc, ng, cores, rep, round(sec, 3),
                     "" if mb is None else round(mb, 1)])

    # cells sweep (n_jobs=1, in-process memory)
    for n in [c for c in CELL_GRID if c < NC] + [NC]:
        for r in range(1, REPS + 1):
            ii = strat_cells(zt, n)
            with MemPeak() as mp:
                sec = fit_once(Xct[ii, :], gkeep, zt[ii], n_jobs=1)
            emit("cells", len(ii), NG, 1, r, sec, mp.mb)
            print(f"  [cells] n={len(ii):5d}  {sec:6.2f}s  {mp.mb:7.0f}MB")

    # genes sweep (cells fixed, n_jobs=1)
    ncf = min(CELLS_FOR_GENE_SWEEP, NC); ci = strat_cells(zt, ncf)
    Xc, ztc = Xct[ci, :], zt[ci]
    for m in [g for g in GENE_GRID if g < NG] + [NG]:
        for r in range(1, REPS + 1):
            gi = rng.choice(NG, size=m, replace=False)
            with MemPeak() as mp:
                sec = fit_once(Xc[:, gi], gkeep[gi], ztc, n_jobs=1)
            emit("genes", ncf, m, 1, r, sec, mp.mb)
            print(f"  [genes] m={m:5d}  {sec:6.2f}s  {mp.mb:7.0f}MB")

    # cores sweep (cells+genes full, vary n_jobs; memory NA)
    for w in CORE_GRID:
        for r in range(1, REPS + 1):
            sec = fit_once(Xct, gkeep, zt, n_jobs=w)
            emit("cores", NC, NG, w, r, sec, None)
            print(f"  [cores] n_jobs={w:2d}  {sec:6.2f}s")

    os.makedirs(RESULTS, exist_ok=True)
    out = os.path.join(RESULTS, "scaling_scritmo.csv")
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["method", "sweep", "n_cells", "n_genes", "cores", "rep", "sec", "peak_mb"])
        w.writerows(rows)
    print("Wrote", out, f"({len(rows)} rows)")

if __name__ == "__main__":
    main()
