#!/usr/bin/env Rscript
# =============================================================================
# 05c_scaling_benchmark.R  —  controlled TIME + PEAK-MEMORY scaling of TimeSCape
# (and MetaCycle as a core-independent reference), mirroring 05b's setup.
#
# Produces the curves the per-cell-type bar chart cannot show, each with wall
# -clock seconds AND peak memory:
#   sweep = "cells"  : vary #cells, gene set fixed   (1 worker; in-process memory)
#   sweep = "genes"  : vary #genes, #cells fixed     (1 worker; in-process memory)
#   sweep = "cores"  : vary #workers, cells+genes fixed (parallel speed-up)
#
# TimeSCape and scRITMO parallelize and are compared core-to-core (scRITMO is
# timed by 11b_scritmo_scaling.py). MetaCycle runs on pseudobulk and does not
# scale with cores, so it is emitted as a single-thread reference.
#
# Run from codes/benchmarking, in the R you used:
#   Rscript 05c_scaling_benchmark.R [dataset_id] [cell_type]
# Defaults: aorta_tempo / largest cell type (SMC; widest cell range).
#
# Output (unified schema, appended by all scaling scripts):
#   results/scaling_timescape.csv   method,sweep,n_cells,n_genes,cores,rep,sec,peak_mb
#   results/scaling_metacycle.csv   (same schema; cores=0 => single-thread ref)
# Memory = peak R heap (gc "max used", MB); measured at 1 worker so it is
# in-process and meaningful. For the cores sweep memory is main-process only
# (workers are separate processes) and is left NA.
# =============================================================================

BENCH_ROOT <- getwd()
source(file.path(BENCH_ROOT, "config.R"))
source(file.path(BENCH_ROOT, "helpers", "pseudobulk.R"))
suppressPackageStartupMessages({
  library(SingleCellExperiment); library(minpack.lm); library(future.apply)
  library(MetaCycle)
})
for (f in c("estimate_phaseR.R", "run_timescape.R", "generate_heatmap.R")) {
  p <- file.path(TIMESCAPE_R_SRC, f); if (file.exists(p)) source(p)
}

args  <- commandArgs(trailingOnly = TRUE)
id    <- if (length(args) >= 1) args[1] else "aorta_tempo"
ctsel <- if (length(args) >= 2) args[2] else NA_character_

# ---- knobs ------------------------------------------------------------------
REPS        <- 3L
CELL_GRID   <- c(250, 500, 1000, 2000, 4000, 8000, 16000)
GENE_GRID   <- c(500, 1000, 2000, 4000, 8000)
MAXCORES    <- max(1L, parallel::detectCores())
CORE_GRID   <- sort(unique(c(1L, 2L, 4L, 8L, MAXCORES)))
CORE_GRID   <- CORE_GRID[CORE_GRID <= MAXCORES]
DETECT_FRAC <- 0.05
CELLS_FOR_GENE_SWEEP <- 3000
RUN_METACYCLE_REF <- TRUE          # also time MetaCycle (PB-20) across cells/genes
PBSIZE      <- 20L; MAXREP <- 5L
P <- if (OPT$period12) 12 else 24; MINPER <- P - 4; MAXPER <- P + 4
set.seed(OPT$seed)

# ---- timers (seconds + peak R heap MB) -------------------------------------
mem_time <- function(expr) {
  gc(reset = TRUE, full = TRUE)
  t0 <- Sys.time(); v <- force(expr)
  sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  g <- gc(full = TRUE)
  list(sec = sec, peak_mb = round(sum(g[, 6]), 1), value = v)   # col 6 = max used (Mb)
}
rows <- list()
emit <- function(method, sweep, nc, ng, cores, rep, sec, mb) {
  rows[[length(rows) + 1]] <<- data.frame(
    method = method, sweep = sweep, n_cells = nc, n_genes = ng,
    cores = cores, rep = rep, sec = round(sec, 3), peak_mb = mb,
    stringsAsFactors = FALSE)
}

# ---- load one cell type -----------------------------------------------------
rds <- file.path(DIR_PREP, paste0(id, ".rds"))
if (!file.exists(rds)) stop("prepared object not found: ", rds)
sce  <- readRDS(rds)
cnts <- SummarizedExperiment::assay(sce, "counts")
zt   <- sce$ZT_hour; ctv <- sce$CellType
tmeta <- build_tmeta(sce, zt_col = "ZT_str")
if (is.na(ctsel)) ctsel <- names(sort(table(ctv), decreasing = TRUE))[1]
cols0 <- which(ctv == ctsel)
C0 <- cnts[, cols0, drop = FALSE]; zt0 <- zt[cols0]
keep <- Matrix::rowMeans(C0 > 0) >= DETECT_FRAC
C0 <- C0[keep, , drop = FALSE]
NG_FULL <- nrow(C0); NC_FULL <- ncol(C0)
message(sprintf("Scaling: %s / %s  (%d cells x %d genes @ >=%.0f%%)  cores grid: %s",
                id, ctsel, NC_FULL, NG_FULL, 100*DETECT_FRAC, paste(CORE_GRID, collapse=",")))

sub_cells <- function(n) {
  zts <- sort(unique(zt0)); idx <- integer(0)
  for (z in zts) { zi <- which(zt0 == z)
    take <- min(length(zi), max(1L, round(n * length(zi) / length(zt0)))); idx <- c(idx, sample(zi, take)) }
  idx
}
ts_fit <- function(Cm, ztv, workers) {
  s <- SingleCellExperiment(assays = list(counts = Cm),
        colData = S4Vectors::DataFrame(ZT_hour = ztv, ZT_str = sprintf("ZT%02d", ztv), CellType = "X"))
  od <- file.path(tempdir(), paste0("ts_", as.integer(runif(1, 1, 1e9))))
  r <- mem_time(run_timescape(s, celltype_col = "CellType", zt_col = "ZT_str", tmeta = tmeta,
        period12 = OPT$period12, norm_str = OPT$norm_str, plot_heat = FALSE,
        outdir = od, n_workers = workers))
  unlink(od, recursive = TRUE, force = TRUE); r
}
meta2d_time <- function(Cm, ztv) {           # pseudobulk-20 -> meta2d (single-thread ref)
  cb <- pseudobulk_replicates(Cm, ztv, n_cells = PBSIZE, max_rep = MAXREP, seed = OPT$seed)
  od <- file.path(tempdir(), paste0("mc_", as.integer(runif(1, 1, 1e9)))); dir.create(od, FALSE, TRUE)
  infile <- file.path(od, "in.csv"); write_meta2d_input(cb$M, cb$zt, infile)
  r <- mem_time(try(MetaCycle::meta2d(infile = infile, outdir = od, filestyle = "csv",
        timepoints = cb$zt, minper = MINPER, maxper = MAXPER, cycMethod = c("JTK", "LS"),
        outIntegration = "onlyIntegration", combinePvalue = "fisher",
        outputFile = TRUE, releaseNote = FALSE), silent = TRUE))
  unlink(od, recursive = TRUE, force = TRUE); r
}

# ---- sweep: CELLS (genes fixed, 1 worker) ----------------------------------
grid_c <- c(CELL_GRID[CELL_GRID < NC_FULL], NC_FULL)
for (n in grid_c) for (r in seq_len(REPS)) {
  ii <- sub_cells(n)
  t <- ts_fit(C0[, ii, drop = FALSE], zt0[ii], workers = 1L)
  emit("TimeSCape", "cells", length(ii), NG_FULL, 1L, r, t$sec, t$peak_mb)
  message(sprintf("  [TS cells] n=%5d  %.2fs  %.0fMB", length(ii), t$sec, t$peak_mb))
  if (RUN_METACYCLE_REF) { m <- meta2d_time(C0[, ii, drop = FALSE], zt0[ii])
    emit("MetaCycle", "cells", length(ii), NG_FULL, 0L, r, m$sec, m$peak_mb) }
}
# ---- sweep: GENES (cells fixed, 1 worker) ----------------------------------
ncf <- min(CELLS_FOR_GENE_SWEEP, NC_FULL); ci <- sub_cells(ncf)
Cc <- C0[, ci, drop = FALSE]; ztc <- zt0[ci]
grid_g <- c(GENE_GRID[GENE_GRID < NG_FULL], NG_FULL)
for (m in grid_g) for (r in seq_len(REPS)) {
  gi <- sample(NG_FULL, m)
  t <- ts_fit(Cc[gi, , drop = FALSE], ztc, workers = 1L)
  emit("TimeSCape", "genes", ncf, m, 1L, r, t$sec, t$peak_mb)
  message(sprintf("  [TS genes] m=%5d  %.2fs  %.0fMB", m, t$sec, t$peak_mb))
  if (RUN_METACYCLE_REF) { mc <- meta2d_time(Cc[gi, , drop = FALSE], ztc)
    emit("MetaCycle", "genes", ncf, m, 0L, r, mc$sec, mc$peak_mb) }
}
# ---- sweep: CORES (cells+genes full) ---------------------------------------
for (w in CORE_GRID) for (r in seq_len(REPS)) {
  t <- ts_fit(C0, zt0, workers = w)
  emit("TimeSCape", "cores", NC_FULL, NG_FULL, w, r, t$sec, NA_real_)  # mem NA: workers out-of-process
  message(sprintf("  [TS cores] w=%2d  %.2fs", w, t$sec))
}
if (RUN_METACYCLE_REF) {                       # single-thread reference (flat vs cores)
  for (r in seq_len(REPS)) { mc <- meta2d_time(C0, zt0)
    emit("MetaCycle", "cores", NC_FULL, NG_FULL, 0L, r, mc$sec, mc$peak_mb) }
}

df <- do.call(rbind, rows)
ts <- df[df$method == "TimeSCape", ]; mc <- df[df$method == "MetaCycle", ]
data.table::fwrite(ts, file.path(DIR_RESULTS, "scaling_timescape.csv"))
if (nrow(mc)) data.table::fwrite(mc, file.path(DIR_RESULTS, "scaling_metacycle.csv"))
message("\nWrote results/scaling_timescape.csv",
        if (nrow(mc)) " and results/scaling_metacycle.csv" else "",
        "  (rows: ", nrow(df), ")")
message("Next: run 11b_scritmo_scaling.py (scRITMO), then make_scaling_figures.py.")
