# =============================================================================
# export_sce_to_mtx.R  —  dump a prepared SCE to the "scexport" intermediate
# (counts.mtx + genes.txt + cells.csv) so 11_scritmo_comparison.py can read it.
# Use it to feed scRITMO any dataset that lives as a prepared .rds (e.g. the fly).
#   Rscript export_sce_to_mtx.R drosophila_braun
#   Rscript export_sce_to_mtx.R drosophila_braun aorta_tempo
# =============================================================================
BENCH_ROOT <- getwd()
source(file.path(BENCH_ROOT, "config.R"))
suppressPackageStartupMessages({ library(Matrix); library(SingleCellExperiment) })
args <- if (exists("BENCH_ARGS")) BENCH_ARGS else commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: Rscript export_sce_to_mtx.R <id> [<id> ...]")

for (id in args) {
  rds <- file.path(DIR_PREP, paste0(id, ".rds"))
  if (!file.exists(rds)) { message("skip ", id, " (no prepared rds)"); next }
  sce <- readRDS(rds)
  X   <- as(SummarizedExperiment::assay(sce, "counts"), "CsparseMatrix")  # genes x cells
  od  <- file.path(DIR_PREP, paste0(id, "_scexport")); dir.create(od, FALSE, TRUE)
  Matrix::writeMM(X, file.path(od, "counts.mtx"))          # python reads .mtx or .mtx.gz
  writeLines(rownames(X), file.path(od, "genes.txt"))
  cd  <- as.data.frame(SingleCellExperiment::colData(sce))
  write.csv(data.frame(cellid   = colnames(X),
                       CellType = cd$CellType,
                       ZT_hour  = cd$ZT_hour,
                       sample   = if (!is.null(cd$sample)) cd$sample else NA),
            file.path(od, "cells.csv"), row.names = FALSE)
  message(sprintf("exported %s -> %s  (%d genes x %d cells)", id, od, nrow(X), ncol(X)))
}
