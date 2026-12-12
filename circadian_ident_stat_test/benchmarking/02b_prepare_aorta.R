# =============================================================================
# 02b_prepare_aorta.R  —  build data/prepared/aorta_tempo.rds from the scexport
# produced by prep_aorta_h5ad.py.  Run this AFTER prep_aorta_h5ad.py, then the
# normal 04_run_timescape.R / 05_pseudobulk_baselines.R work on aorta_tempo.
#   Rscript 02b_prepare_aorta.R
# =============================================================================
BENCH_ROOT <- getwd()
source(file.path(BENCH_ROOT, "config.R"))
source(file.path(BENCH_ROOT, "helpers", "geo_utils.R"))
suppressPackageStartupMessages({ library(Matrix); library(SingleCellExperiment) })

exp_dir <- file.path(DIR_PREP, "aorta_tempo_scexport")
mtx_gz  <- file.path(exp_dir, "counts.mtx.gz")
mtx     <- file.path(exp_dir, "counts.mtx")
src     <- if (file.exists(mtx_gz)) gzfile(mtx_gz) else mtx
if (!file.exists(mtx_gz) && !file.info(mtx)$size) stop("no counts matrix in ", exp_dir)

X <- Matrix::readMM(src)                      # genes x cells
X <- as(X, "CsparseMatrix")
genes <- readLines(file.path(exp_dir, "genes.txt"))
cells <- read.csv(file.path(exp_dir, "cells.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(X) == length(genes), ncol(X) == nrow(cells))
rownames(X) <- make.unique(genes)             # guard against duplicate symbols
colnames(X) <- cells$cellid

sce <- make_sce(X, cells$ZT_hour, cell_type = cells$CellType, sample = cells$sample)
out <- file.path(DIR_PREP, "aorta_tempo.rds")
saveRDS(sce, out)
message(sprintf("saved %s  (%d genes x %d cells; cell types: %s; ZT: %s)",
                basename(out), nrow(sce), ncol(sce),
                paste(sort(unique(cells$CellType)), collapse = ", "),
                paste(sort(unique(cells$ZT_hour)),  collapse = ",")))
