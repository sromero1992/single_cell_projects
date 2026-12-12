# =============================================================================
# 05_pseudobulk_baselines.R  —  MetaCycle (JTK / LS / ARS) on pseudobulk
# =============================================================================
# The fair bulk-method comparison: aggregate each single-cell dataset to
# per-(cell type, ZT) means and run MetaCycle::meta2d, which wraps JTK_CYCLE,
# Lomb-Scargle and ARSER. Optionally also run RAIN. Output goes to
# results/<id>/pseudobulk/<CellType>/. This is the "treat single cell as
# pseudo-bulk" baseline TimeSCape is argued to improve on.
# =============================================================================

BENCH_ROOT <- getwd()   # always the current working dir; setwd() to this folder first
source(file.path(BENCH_ROOT, "config.R"))
source(file.path(BENCH_ROOT, "helpers", "pseudobulk.R"))
suppressPackageStartupMessages({ library(SingleCellExperiment); library(MetaCycle) })
have_rain <- requireNamespace("rain", quietly = TRUE)

args <- if (exists("BENCH_ARGS")) BENCH_ARGS else commandArgs(trailingOnly = TRUE)
ids  <- if (length(args)) args else names(sc_datasets())

run_meta2d <- function(infile, zt_hours, outdir) {
  MetaCycle::meta2d(
    infile     = infile,
    outdir     = outdir,
    filestyle  = "csv",
    timepoints = zt_hours,
    minper     = if (OPT$period12) 12 else 20,
    maxper     = if (OPT$period12) 12 else 28,
    cycMethod  = c("JTK", "LS", "ARS"),
    outIntegration = "both",
    releaseNote = FALSE
  )
}

for (id in ids) {
  rds <- file.path(DIR_PREP, paste0(id, ".rds"))
  if (!file.exists(rds)) { message("skip ", id, " (no prepared object)"); next }
  message("\n== pseudobulk baselines: ", id, " ==")
  sce <- readRDS(rds)
  cnts <- SummarizedExperiment::assay(sce, "counts")
  zt   <- sce$ZT_hour
  ct   <- sce$CellType

  pb <- pseudobulk_means(cnts, zt, ct, min_tp = 4L)
  if (!length(pb)) { message("  no cell type had >= 4 ZT points"); next }

  for (this_ct in names(pb)) {
    M   <- pb[[this_ct]]
    zth <- as.integer(sub("ZT", "", colnames(M)))
    safe <- gsub("[^A-Za-z0-9_]+", "_", this_ct)
    od   <- file.path(DIR_RESULTS, id, "pseudobulk", safe)
    dir.create(od, showWarnings = FALSE, recursive = TRUE)
    infile <- file.path(od, "pseudobulk_input.csv")
    write_meta2d_input(M, zth, infile)

    tryCatch(run_meta2d(infile, zth, od),
             error = function(e) message("  ! meta2d failed for ", this_ct, ": ",
                                         conditionMessage(e)))

    if (have_rain) tryCatch({
      r <- rain::rain(t(M), period = if (OPT$period12) 12 else 24,
                      deltat = min(diff(sort(unique(zth)))), method = "independent")
      data.table::fwrite(data.frame(Gene = rownames(M), r),
                         file.path(od, "rain_result.csv"))
    }, error = function(e) message("  ! RAIN failed for ", this_ct))
    message("  ", this_ct, ": ", nrow(M), " genes x ", ncol(M), " ZT -> ", od)
  }
}
message("\nPseudobulk baselines complete. Next: 06_bulk_concordance.R")
