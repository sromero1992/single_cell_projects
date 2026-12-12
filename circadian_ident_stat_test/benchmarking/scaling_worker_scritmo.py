#!/usr/bin/env python3
# scaling_worker_scritmo.py  —  one scRITMO glm_gene_fit on a pre-written subset.
# Called by scaling_rss.py (which measures the process's peak RSS externally).
# Usage:  python scaling_worker_scritmo.py <subset_dir> <n_jobs>
# Reads <subset_dir>/counts.mtx (genes x cells), genes.txt, zt.txt.
# Prints exactly one line:  SEC=<fit_seconds>
import os, sys, time
import numpy as np
from scipy.io import mmread
from scipy.sparse import csr_matrix

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scRITMO", "src"))
if REPO not in sys.path:
    sys.path.insert(0, REPO)
import anndata as ad
from scritmo.glm import glm_gene_fit

subdir = sys.argv[1]; n_jobs = int(sys.argv[2])
M = mmread(os.path.join(subdir, "counts.mtx"))          # genes x cells
X = csr_matrix(M).T.tocsr()                             # cells x genes
genes = [l.strip() for l in open(os.path.join(subdir, "genes.txt"))]
zt = np.array([float(x) for x in open(os.path.join(subdir, "zt.txt")).read().split()])

counts_full = np.asarray(X.sum(axis=1)).ravel().astype(np.float64)
adata = ad.AnnData(X=X.astype(np.float64)); adata.var_names = genes
phases = zt * 2.0 * np.pi / 24.0

t0 = time.time()
glm_gene_fit(adata, phases, counts=counts_full, layer=None,
             fixed_disp=0.1, fit_disp=False, noise_model="nb",
             outlier_threshold=98.0, n_harmonics=1, disp_mom=False,
             n_jobs=n_jobs, show_warnings=False)
print("SEC=%.4f" % (time.time() - t0))
