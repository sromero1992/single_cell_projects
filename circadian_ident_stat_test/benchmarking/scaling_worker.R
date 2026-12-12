#!/usr/bin/env Rscript
# scaling_worker.R  —  one TimeSCape or MetaCycle fit on a pre-written subset.
# Called by scaling_rss.py (which measures the process's peak RSS externally).
# Usage:  Rscript scaling_worker.R <subset_dir> <timescape|metacycle> <cores>
# Reads <subset_dir>/counts.mtx (genes x cells), genes.txt, zt.txt.
# Prints exactly one line:  SEC=<fit_seconds>
# Must be run from codes/benchmarking (so config.R + helpers resolve).

args   <- commandArgs(trailingOnly = TRUE)
subdir <- args[1]; method <- args[2]; cores <- as.integer(args[3])

source("config.R")
for (f in c("estimate_phaseR.R", "run_timescape.R", "generate_heatmap.R")) {
  p <- file.path(TIMESCAPE_R_SRC, f); if (file.exists(p)) source(p)
}
suppressPackageStartupMessages({
  library(Matrix); library(SingleCellExperiment)
  library(minpack.lm); library(future.apply)
  if (method == "metacycle") library(MetaCycle)
})

C  <- as(Matrix::readMM(file.path(subdir, "counts.mtx")), "CsparseMatrix")  # genes x cells
rownames(C) <- readLines(file.path(subdir, "genes.txt"))
zt <- as.numeric(readLines(file.path(subdir, "zt.txt")))
sce <- SingleCellExperiment(
  assays  = list(counts = C),
  colData = S4Vectors::DataFrame(ZT_hour = zt, ZT_str = sprintf("ZT%02d", zt), CellType = "X"))
tmeta <- build_tmeta(sce, zt_col = "ZT_str")

t0 <- Sys.time()
if (method == "timescape") {
  run_timescape(sce, celltype_col = "CellType", zt_col = "ZT_str", tmeta = tmeta,
                period12 = OPT$period12, norm_str = OPT$norm_str, plot_heat = FALSE,
                outdir = file.path(tempdir(), "o"), n_workers = cores)
} else {
  source(file.path(getwd(), "helpers", "pseudobulk.R"))
  cb <- pseudobulk_replicates(C, zt, n_cells = 20L, max_rep = 5L, seed = OPT$seed)
  od <- file.path(tempdir(), "m"); dir.create(od, FALSE, TRUE)
  infile <- file.path(od, "in.csv"); write_meta2d_input(cb$M, cb$zt, infile)
  P <- if (OPT$period12) 12 else 24
  invisible(MetaCycle::meta2d(
    infile = infile, outdir = od, filestyle = "csv", timepoints = cb$zt,
    minper = P - 4, maxper = P + 4, cycMethod = c("JTK", "LS"),
    outIntegration = "onlyIntegration", combinePvalue = "fisher",
    outputFile = TRUE, releaseNote = FALSE))
}
cat(sprintf("SEC=%.4f\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
