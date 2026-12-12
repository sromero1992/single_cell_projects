#!/usr/bin/env python3
# =============================================================================
# prep_aorta_h5ad.py  —  convert the four Tempo aorta .h5ad files into the
# benchmark's standard "scexport" intermediate (genes x cells .mtx + metadata),
# which 02b_prepare_aorta.R turns into data/prepared/aorta_tempo.rds and which
# 11_scritmo_comparison.py reads directly.
#
#   python3 prep_aorta_h5ad.py
#
# Input  : data/raw/aorta_tempo/{endothelial,fibroblast,macrophage,smc}/adata.h5ad
# Output : data/prepared/aorta_tempo_scexport/{counts.mtx.gz, genes.txt, cells.csv}
#   counts.mtx.gz : genes x cells, raw integer counts (sparse)
#   genes.txt     : one gene symbol per row  (row order of the matrix)
#   cells.csv     : cellid,CellType,ZT_hour,sample  (column order of the matrix)
# =============================================================================
import os, gzip, csv
import numpy as np
import h5py
from scipy.sparse import csr_matrix, hstack
from scipy.io import mmwrite

RAW   = "data/raw/aorta_tempo"
OUT   = "data/prepared/aorta_tempo_scexport"
# folder name -> readable, publication cell-type label
CTMAP = {"endothelial": "Endothelial", "fibroblast": "Fibroblast",
         "macrophage":  "Macrophage",  "smc":        "SMC"}

def dec(x): return x.decode() if isinstance(x, bytes) else str(x)

def read_h5ad_counts(path):
    """Return (genes[list], barcodes[list], zt[np.int], X_genes_by_cells csc)."""
    f = h5py.File(path, "r")
    Xg = f["X"]
    shape = tuple(int(s) for s in Xg.attrs["shape"])     # (n_cells, n_genes)
    X = csr_matrix((Xg["data"][:], Xg["indices"][:], Xg["indptr"][:]), shape=shape)
    genes    = [dec(g) for g in f["var"]["index"][:]]
    barcodes = [dec(b) for b in f["obs"]["index"][:]]
    zt       = np.asarray(f["obs"]["zt"][:]).astype(int)
    f.close()
    # transpose -> genes x cells
    return genes, barcodes, zt, X.T.tocsc()

os.makedirs(OUT, exist_ok=True)
ref_genes = None
blocks, cells = [], []   # cells: (cellid, CellType, ZT_hour, sample)
for folder in ["endothelial", "fibroblast", "macrophage", "smc"]:
    p = os.path.join(RAW, folder, "adata.h5ad")
    if not os.path.exists(p):
        print("  ! missing", p); continue
    genes, barcodes, zt, Xgc = read_h5ad_counts(p)
    if ref_genes is None:
        ref_genes = genes
    elif genes != ref_genes:
        raise SystemExit(f"gene order differs in {folder}; align before concatenating.")
    ct = CTMAP[folder]
    for bc, z in zip(barcodes, zt):
        cells.append((f"{ct}|{bc}", ct, int(z), f"ZT{int(z):02d}"))
    blocks.append(Xgc)
    print(f"  {ct:12s}: {Xgc.shape[0]} genes x {Xgc.shape[1]} cells  (ZT {sorted(set(zt.tolist()))})")

X = hstack(blocks).tocoo()
X.data = np.rint(X.data).astype(np.int32)                # ensure integer counts
print(f"  combined: {X.shape[0]} genes x {X.shape[1]} cells, nnz={X.nnz}")

# write genes
with open(os.path.join(OUT, "genes.txt"), "w") as fh:
    fh.write("\n".join(ref_genes) + "\n")
# write cells
with open(os.path.join(OUT, "cells.csv"), "w", newline="") as fh:
    wtr = csv.writer(fh); wtr.writerow(["cellid", "CellType", "ZT_hour", "sample"])
    wtr.writerows(cells)
# write matrix (genes x cells), gzip
tmp = os.path.join(OUT, "counts.mtx")
mmwrite(tmp, X, field="integer", symmetry="general")
with open(tmp, "rb") as fin, gzip.open(tmp + ".gz", "wb") as fout:
    fout.writelines(fin)
os.remove(tmp)
print("  wrote", OUT, "-> counts.mtx.gz, genes.txt, cells.csv")
