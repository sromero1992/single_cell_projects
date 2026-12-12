#!/usr/bin/env python3
# =============================================================================
# 11_scritmo_comparison.py  —  run scRITMO's harmonic NB-GLM rhythm detector
# (scritmo.glm.glm_gene_fit) on the SAME per-cell-type matrices TimeSCape sees,
# against the KNOWN ZT labels, and compare the two call sets.
#
# This is the apples-to-apples comparator: glm_gene_fit fits, per gene, a
# single-harmonic negative-binomial GLM  log(mu_cg) = log(s_c) + m_g +
# A_g cos(theta_c - phi_g)  with theta_c fixed to the cell's ZT, and tests
# rhythmicity by a likelihood-ratio test vs a flat model (BH-corrected).
#
# Run it in the scRITMO conda env (python>=3.11, torch, scanpy, anndata, ...):
#   conda activate scritmo-env
#   python3 11_scritmo_comparison.py aorta_tempo drosophila_braun
#
# Inputs  (per dataset <id>):
#   data/prepared/<id>_scexport/{counts.mtx[.gz], genes.txt, cells.csv}
#     - aorta_tempo : written by prep_aorta_h5ad.py
#     - drosophila_braun / others : written by export_sce_to_mtx.R
# Outputs (per dataset <id>, under results/<id>/scritmo/):
#   <id>_scritmo_calls.csv            all fitted genes x cell type
#   <id>_scritmo_confident_calls.csv  BH<alpha subset (schema parallels TimeSCape)
#   scritmo_vs_timescape_summary.csv  per-cell-type overlap vs TimeSCape calls
# =============================================================================
import os, sys, gzip, argparse, re
import numpy as np
import pandas as pd

# --- make the local scRITMO checkout importable without installing ----------
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scRITMO", "src"))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

import anndata as ad
from scipy.io import mmread
from scipy.sparse import csr_matrix
from scritmo.glm import glm_gene_fit  # noqa: E402

PREP    = "data/prepared"
RESULTS = "results"
ALPHA   = 0.05
MIN_FRAC = 0.05      # keep genes detected in >= this fraction of a cell type's cells
TWO_PI  = 2.0 * np.pi

def _safe_ct(x):
    """canonical cell-type key matching the pipeline's filename sanitization"""
    v = re.sub(r'[^A-Za-z0-9_]', '_', str(x).strip())
    v = re.sub(r'_+', '_', v)
    return v.strip('_')

# organism-appropriate core-clock panels (for the recall column)
CLOCK_MOUSE = ["Arntl", "Bmal1", "Clock", "Npas2", "Per1", "Per2", "Per3",
               "Cry1", "Cry2", "Nr1d1", "Nr1d2", "Rora", "Rorc", "Dbp",
               "Tef", "Hlf", "Ciart", "Bhlhe40", "Bhlhe41"]
CLOCK_FLY   = ["per", "tim", "Clk", "cyc", "vri", "Pdp1", "cry", "cwo", "sgg"]

def clock_set(dataset_id):
    return CLOCK_FLY if "droso" in dataset_id.lower() or "fly" in dataset_id.lower() else CLOCK_MOUSE

def load_scexport(idir):
    mgz, mraw = os.path.join(idir, "counts.mtx.gz"), os.path.join(idir, "counts.mtx")
    if os.path.exists(mgz) and os.path.getsize(mgz) > 0:
        with gzip.open(mgz, "rb") as fh:
            M = mmread(fh)                       # genes x cells
    elif os.path.exists(mraw) and os.path.getsize(mraw) > 0:
        M = mmread(mraw)
    else:
        raise FileNotFoundError(f"no counts.mtx[.gz] in {idir}")
    genes = [l.strip() for l in open(os.path.join(idir, "genes.txt"))]
    cells = pd.read_csv(os.path.join(idir, "cells.csv"))
    X = csr_matrix(M).T.tocsr()                  # -> cells x genes
    return X, genes, cells

def circ_phase_diff_h(a, b, period=24.0):
    """median absolute wrapped phase difference in hours."""
    d = np.abs((np.asarray(a) - np.asarray(b) + period / 2) % period - period / 2)
    return float(np.median(d)) if len(d) else np.nan

def run_dataset(dataset_id):
    idir = os.path.join(PREP, dataset_id + "_scexport")
    if not os.path.isdir(idir):
        print(f"[skip] {dataset_id}: {idir} not found "
              f"(run prep_aorta_h5ad.py or export_sce_to_mtx.R first)")
        return
    print(f"\n==== scRITMO on {dataset_id} ====")
    X, genes, cells = load_scexport(idir)
    genes = np.asarray(genes)
    outdir = os.path.join(RESULTS, dataset_id, "scritmo")
    os.makedirs(outdir, exist_ok=True)

    # TimeSCape confident calls for the overlap comparison (optional)
    ts_path = os.path.join(RESULTS, dataset_id, "timescape",
                           f"{dataset_id}_confident_calls.csv")
    ts = pd.read_csv(ts_path) if os.path.exists(ts_path) else None
    if ts is None:
        print(f"  (no TimeSCape calls at {ts_path}; writing scRITMO side only)")

    all_calls, summary = [], []
    for ct in sorted(pd.unique(cells["CellType"])):
        sel = (cells["CellType"] == ct).values
        if int(sel.sum()) < 10:
            print(f"  [skip] {ct}: <10 cells"); continue
        zt = cells.loc[sel, "ZT_hour"].to_numpy(dtype=float)
        if len(np.unique(zt)) < 3:
            print(f"  [skip] {ct}: <3 timepoints"); continue
        Xct = X[sel, :]
        # genome-wide library size per cell (NB offset must be true depth, not
        # the filtered-gene subset sum) -- computed over ALL genes before filtering
        counts_full = np.asarray(Xct.sum(axis=1)).ravel().astype(np.float64)
        # keep genes detected in >= MIN_FRAC of this cell type's cells
        det = np.asarray((Xct > 0).sum(axis=0)).ravel()
        keep = det >= max(10, MIN_FRAC * Xct.shape[0])
        g_keep = genes[keep].tolist()
        adata = ad.AnnData(X=Xct[:, keep].astype(np.float64))
        adata.var_names = g_keep
        phases = zt * TWO_PI / 24.0               # ZT hours -> radians

        print(f"  {ct}: {Xct.shape[0]} cells, {len(g_keep)} genes "
              f"(ZT {sorted(set(zt.astype(int).tolist()))})")
        params = glm_gene_fit(
            adata, phases, counts=counts_full, layer=None,
            fixed_disp=0.1, fit_disp=False, noise_model="nb",
            outlier_threshold=98.0, n_harmonics=1, disp_mom=False, n_jobs=-1,
            show_warnings=False,
        )
        if params is None or not len(params):
            print(f"    ! no fits for {ct}"); continue

        acro24 = (params["phase"].to_numpy() % TWO_PI) * 24.0 / TWO_PI
        df = pd.DataFrame({
            "CellType":     ct,
            "Genes":        params.index.to_numpy(),
            "Amp":          params["amp"].to_numpy(),            # log-space amplitude
            "Mesor":        params["a_0"].to_numpy(),            # log baseline
            "Acrophase_24": acro24,
            "Period":       24.0,
            "pvalue":       params["pvalue"].to_numpy(),
            "pvalue_adj":   params["pvalue_correctedBH"].to_numpy(),
            "BIC_delta":    params["BIC"].to_numpy() if "BIC" in params else np.nan,
            "r2":           params["r2"].to_numpy() if "r2" in params else np.nan,
        })
        all_calls.append(df)

        sc_hits = set(df.loc[df["pvalue_adj"] < ALPHA, "Genes"])
        ci = lambda s: {str(x).upper() for x in s}
        cset = clock_set(dataset_id)
        row = {"dataset": dataset_id, "CellType": ct,
               "n_genes_tested": len(df), "scritmo_calls": len(sc_hits),
               "scritmo_clock_recall": round(np.mean([c.upper() in ci(sc_hits) for c in cset]), 3)}
        if ts is not None and "CellType" in ts.columns:
            ts_ct = ts[ts["CellType"].astype(str).map(_safe_ct) == _safe_ct(ct)]
            ts_hits = set(ts_ct["Genes"])
            both = sc_hits & ts_hits
            uni  = sc_hits | ts_hits
            row.update({
                "timescape_calls": len(ts_hits), "both": len(both),
                "jaccard":       round(len(both) / len(uni), 3) if uni else np.nan,
                "overlap_coef":  round(len(both) / min(len(sc_hits), len(ts_hits)), 3)
                                 if sc_hits and ts_hits else np.nan,
                "ts_clock_recall": round(np.mean([c.upper() in ci(ts_hits) for c in cset]), 3),
            })
            if len(both) >= 3 and "Acrophase_24" in ts_ct.columns:
                sc_ph = df.set_index("Genes").loc[list(both), "Acrophase_24"].to_numpy()
                ts_ph = ts_ct.set_index("Genes").loc[list(both), "Acrophase_24"].to_numpy()
                row["median_phase_diff_h"] = round(circ_phase_diff_h(sc_ph, ts_ph), 2)
        summary.append(row)

    if not all_calls:
        print(f"  no cell types produced calls for {dataset_id}"); return
    calls = pd.concat(all_calls, ignore_index=True)
    calls.to_csv(os.path.join(outdir, f"{dataset_id}_scritmo_calls.csv"), index=False)
    conf = calls[calls["pvalue_adj"] < ALPHA].copy()
    conf.to_csv(os.path.join(outdir, f"{dataset_id}_scritmo_confident_calls.csv"), index=False)
    pd.DataFrame(summary).to_csv(
        os.path.join(outdir, "scritmo_vs_timescape_summary.csv"), index=False)
    print(f"  wrote {outdir}/  ({len(conf)} confident calls across "
          f"{calls['CellType'].nunique()} cell types)")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("datasets", nargs="*", default=["aorta_tempo", "drosophila_braun"],
                    help="dataset ids (default: aorta_tempo drosophila_braun)")
    a = ap.parse_args()
    ids = a.datasets or ["aorta_tempo", "drosophila_braun"]
    for d in ids:
        run_dataset(d)
    print("\nscRITMO comparison complete -> results/<id>/scritmo/")

if __name__ == "__main__":
    main()
