#!/usr/bin/env python3
# =============================================================================
# scaling_rss.py  —  controlled TIME + OS PEAK-RSS scaling, measured IDENTICALLY
# across languages. Each single fit runs in its own subprocess; this orchestrator
# samples that subprocess's whole-tree resident memory (psutil), so TimeSCape (R),
# MetaCycle (R) and scRITMO (Python) are directly comparable in MB.
#
# This SUPERSEDES the in-process-memory versions (05c_scaling_benchmark.R +
# 11b_scritmo_scaling.py) when you want cross-language comparable memory.
# Time = pure fit time (measured inside each worker, excludes interpreter start);
# Memory = peak RSS of the worker process tree (interpreter + libs + subset + fit),
# i.e. the real RAM the tool needs. Subsets are written to disk by this script so
# memory scales with the subset, not the whole dataset.
#
# Run from codes/benchmarking (needs psutil in the launching env):
#   python3 scaling_rss.py [dataset_id] [cell_type]
# Defaults: aorta_tempo / largest cell type.
#
# Output: results/scaling_combined.csv
#   method, sweep, n_cells, n_genes, cores, rep, sec, peak_rss_mb
#
# Workers (must sit beside this file): scaling_worker.R , scaling_worker_scritmo.py
# The R worker needs config.R + the TimeSCape R sources (same as 05b); the scRITMO
# worker needs the scRITMO env. Run this script from the scRITMO env so its
# subprocess inherits it; the R worker is called via Rscript on PATH.
# =============================================================================
import os, sys, time, csv, threading, tempfile, shutil, subprocess
import numpy as np, pandas as pd
from scipy.io import mmread, mmwrite
from scipy.sparse import csr_matrix

try:
    import psutil
except Exception:
    sys.exit("psutil is required:  pip install psutil")

PREP, RESULTS = "data/prepared", "results"
MIN_FRAC = 0.05
REPS = 3
CELL_GRID = [250, 500, 1000, 2000, 4000, 8000, 16000]
GENE_GRID = [500, 1000, 2000, 4000, 8000]
GENE_SWEEP_CELLS = [3000, 8000]   # genes sweep is run at EACH of these fixed cell counts
# Cap the core sweep at PHYSICAL cores: hyperthreads (logical cores) give little
# speed-up for CPU-bound fitting and would show a misleading plateau.
_phys = psutil.cpu_count(logical=False)
_log  = psutil.cpu_count(logical=True) or os.cpu_count() or 1
if not _phys or _phys < 1:          # Windows sometimes returns None -> assume 2-way SMT
    _phys = max(1, _log // 2)
MAXCORES = _phys                    # cap at PHYSICAL cores, not logical threads
CORE_GRID = sorted({c for c in (1, 2, 4, 8, 16, MAXCORES) if c <= MAXCORES})
SEED = 1
rng = np.random.default_rng(SEED)
RSCRIPT = os.environ.get("RSCRIPT", "Rscript")
HERE = os.path.dirname(os.path.abspath(__file__))

def load_scexport(idir):
    import gzip
    mgz, mraw = os.path.join(idir, "counts.mtx.gz"), os.path.join(idir, "counts.mtx")
    if os.path.exists(mgz) and os.path.getsize(mgz) > 0:
        with gzip.open(mgz, "rb") as fh: M = mmread(fh)
    else:
        M = mmread(mraw)
    genes = np.asarray([l.strip() for l in open(os.path.join(idir, "genes.txt"))])
    cells = pd.read_csv(os.path.join(idir, "cells.csv"))
    X = csr_matrix(M).T.tocsr()                      # cells x genes
    return X, genes, cells

def strat_cells(zt, n):
    idx = []
    for z in np.unique(zt):
        zi = np.where(zt == z)[0]
        take = min(len(zi), max(1, round(n * len(zi) / len(zt))))
        idx.extend(rng.choice(zi, size=take, replace=False).tolist())
    return np.array(sorted(idx))

def write_subset(Xcg, genes, zt):
    """Xcg: cells x genes subset. Write genes x cells counts.mtx + genes.txt + zt.txt."""
    sd = tempfile.mkdtemp(prefix="scal_")
    mmwrite(os.path.join(sd, "counts"), Xcg.T.tocoo())       # -> counts.mtx (genes x cells)
    with open(os.path.join(sd, "genes.txt"), "w") as f:
        f.write("\n".join(map(str, genes)))
    with open(os.path.join(sd, "zt.txt"), "w") as f:
        f.write("\n".join("%g" % z for z in zt))
    return sd

def run_measure(cmd):
    """Run cmd, sample whole-tree peak RSS (MB), return (sec_from_worker, peak_mb)."""
    proc = subprocess.Popen(cmd, cwd=HERE, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    p = psutil.Process(proc.pid); peak = [0]
    stop = threading.Event()
    def sample():
        while not stop.is_set():
            try:
                rss = p.memory_info().rss
                for c in p.children(recursive=True):
                    try: rss += c.memory_info().rss
                    except Exception: pass
                peak[0] = max(peak[0], rss)
            except Exception: pass
            time.sleep(0.02)
    t = threading.Thread(target=sample, daemon=True); t.start()
    out, _ = proc.communicate(); stop.set(); t.join(timeout=1)
    sec = np.nan
    for ln in out.splitlines():
        if ln.startswith("SEC="):
            try: sec = float(ln.split("=", 1)[1])
            except Exception: pass
    if np.isnan(sec):
        sys.stderr.write(out + "\n")      # surface worker errors
    return sec, peak[0] / 1e6

def main():
    dataset = sys.argv[1] if len(sys.argv) > 1 else "aorta_tempo"
    ctsel   = sys.argv[2] if len(sys.argv) > 2 else None
    SWEEP   = sys.argv[3].lower() if len(sys.argv) > 3 else "all"   # all|cells|genes|cores
    GENE_CELLS = ([int(x) for x in sys.argv[4].split(",")]
                  if len(sys.argv) > 4 else GENE_SWEEP_CELLS)
    idir = os.path.join(PREP, dataset + "_scexport")
    if not os.path.isdir(idir): sys.exit(f"{idir} not found")
    X, genes, cells = load_scexport(idir)
    if ctsel is None: ctsel = cells["CellType"].value_counts().idxmax()
    sel = (cells["CellType"] == ctsel).values
    zt = cells.loc[sel, "ZT_hour"].to_numpy(float); Xct = X[sel, :]
    det = np.asarray((Xct > 0).sum(axis=0)).ravel()
    keep = det >= max(10, MIN_FRAC * Xct.shape[0])
    Xct, gkeep = Xct[:, keep], genes[keep]
    NC, NG = Xct.shape
    print(f"{dataset}/{ctsel}: {NC} cells x {NG} genes | cores {CORE_GRID} | Rscript='{RSCRIPT}'")

    os.makedirs(RESULTS, exist_ok=True)
    out = os.path.join(RESULTS, "scaling_combined.csv")
    _append = SWEEP != "all" and os.path.exists(out)   # single-sweep run tops up existing CSV
    _f = open(out, "a" if _append else "w", newline=""); _w = csv.writer(_f)
    if not _append:
        _w.writerow(["method", "sweep", "n_cells", "n_genes", "cores", "rep", "sec", "peak_rss_mb"])
    _f.flush()
    rows = []
    def do(method, sweep, cell_idx, gene_idx, cores, rep):
        Xs = Xct[cell_idx][:, gene_idx]
        sd = write_subset(Xs, gkeep[gene_idx], zt[cell_idx])
        try:
            if method == "scRITMO":
                cmd = [sys.executable, os.path.join(HERE, "scaling_worker_scritmo.py"), sd, str(cores)]
            else:   # TimeSCape or MetaCycle -> R worker
                cmd = [RSCRIPT, os.path.join(HERE, "scaling_worker.R"), sd,
                       "timescape" if method == "TimeSCape" else "metacycle", str(cores)]
            sec, mb = run_measure(cmd)
        finally:
            shutil.rmtree(sd, ignore_errors=True)
        rows.append([method, sweep, len(cell_idx), len(gene_idx), cores, rep,
                     round(sec, 3) if sec == sec else "", round(mb, 1)])
        _w.writerow(rows[-1]); _f.flush()
        print(f"  {method:9s} {sweep:5s} cells={len(cell_idx):5d} genes={len(gene_idx):5d} "
              f"cores={cores:2d} rep={rep}  {sec:7.2f}s  {mb:7.0f}MB")

    all_genes = np.arange(NG)
    # cells sweep (cores=1)
    if SWEEP in ("all", "cells"):
        for n in [c for c in CELL_GRID if c < NC] + [NC]:
            for r in range(1, REPS + 1):
                ci = strat_cells(zt, n)
                do("TimeSCape", "cells", ci, all_genes, 1, r)
                do("scRITMO",   "cells", ci, all_genes, 1, r)
                do("MetaCycle", "cells", ci, all_genes, 0, r)
    # genes sweep (cores=1), run at EACH fixed cell count in GENE_CELLS
    if SWEEP in ("all", "genes"):
        for ncf_t in GENE_CELLS:
            ncf = min(ncf_t, NC); cif = strat_cells(zt, ncf)
            for m in [g for g in GENE_GRID if g < NG] + [NG]:
                for r in range(1, REPS + 1):
                    gi = rng.choice(NG, size=m, replace=False)
                    do("TimeSCape", "genes", cif, gi, 1, r)
                    do("scRITMO",   "genes", cif, gi, 1, r)
                    do("MetaCycle", "genes", cif, gi, 0, r)
    # cores sweep (full cells+genes)
    if SWEEP in ("all", "cores"):
        for w in CORE_GRID:
            for r in range(1, REPS + 1):
                do("TimeSCape", "cores", np.arange(NC), all_genes, w, r)
                do("scRITMO",   "cores", np.arange(NC), all_genes, w, r)
        for r in range(1, REPS + 1):        # MetaCycle flat reference
            do("MetaCycle", "cores", np.arange(NC), all_genes, 0, r)

    _f.close()
    print("Wrote", out, f"({len(rows)} rows, saved incrementally). Now: python make_scaling_figures.py")

if __name__ == "__main__":
    main()
