# =============================================================================
# 04_run_timescape.R  —  run TimeSCape on every prepared single-cell dataset
# =============================================================================
# Sources the TimeSCape R package directly from the project (no install needed)
# and writes per-dataset output under results/<id>/timescape/.
#   Rscript 04_run_timescape.R            # all prepared sc datasets
#   Rscript 04_run_timescape.R scn_wen    # one dataset
# =============================================================================

BENCH_ROOT <- getwd()   # always the current working dir; setwd() to this folder first
source(file.path(BENCH_ROOT, "config.R"))

suppressPackageStartupMessages({
  library(SingleCellExperiment); library(minpack.lm); library(future.apply)
})

# --- load TimeSCape package sources ------------------------------------------
ts_files <- c("estimate_phaseR.R", "run_timescape.R", "generate_heatmap.R")
for (f in ts_files) {
  p <- file.path(TIMESCAPE_R_SRC, f)
  if (!file.exists(p)) stop("TimeSCape source not found: ", p,
                            "\nFix TIMESCAPE_R_SRC in config.R.")
  source(p)
}

args <- if (exists("BENCH_ARGS")) BENCH_ARGS else commandArgs(trailingOnly = TRUE)
ids  <- if (length(args)) args else names(sc_datasets())

for (id in ids) {
  rds <- file.path(DIR_PREP, paste0(id, ".rds"))
  if (!file.exists(rds)) { message("skip ", id, " (no prepared object)"); next }
  message("\n== TimeSCape: ", id, " ==")
  sce   <- readRDS(rds)
  outdir <- file.path(DIR_RESULTS, id, "timescape")
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  tmeta <- build_tmeta(sce, zt_col = "ZT_str")
  print(tmeta)

  res <- run_timescape(
    sce,
    celltype_col = "CellType",
    zt_col       = "ZT_str",
    tmeta        = tmeta,
    period12     = OPT$period12,
    norm_str     = OPT$norm_str,
    plot_heat    = FALSE,
    outdir       = outdir,
    n_workers    = OPT$n_workers
  )
  saveRDS(res, file.path(outdir, paste0(id, "_timescape_result.rds")))

  # tidy: one combined table of confident calls across cell types
  conf <- do.call(rbind, lapply(names(res), function(ct) {
    T1 <- res[[ct]]$T1; if (is.null(T1) || !nrow(T1)) return(NULL)
    hit <- OPT$ts_call(T1, OPT$alpha)
    if (!any(hit)) return(NULL)
    data.frame(CellType = ct, T1[hit, , drop = FALSE], row.names = NULL)
  }))
  if (!is.null(conf))
    data.table::fwrite(conf, file.path(outdir, paste0(id, "_confident_calls.csv")))
  message(sprintf("  cell types: %d | confident genes total: %d",
                  length(res), if (is.null(conf)) 0 else nrow(conf)))
}
message("\nTimeSCape runs complete -> results/<id>/timescape/")
