# =============================================================================
# 05b_pseudobulk_timing.R  —  runtime + hits: TimeSCape vs the "modern"
# pseudobulk->bulk-detector route (mean-ZT, pseudobulk-of-20, pseudobulk-of-50
# cells, each fed to MetaCycle JTK+LS).
#
# This is the head-to-head that shows the compute cost of what people do now
# (aggregate cells into pseudobulk replicates, then run a bulk rhythm detector)
# against TimeSCape's single-cell fit, on IDENTICAL per-cell-type gene sets so
# the wall-clock numbers are comparable. Timed per cell type:
#     TimeSCape (sc)        run_timescape() on the cells
#     MetaCycle (Mean ZT)   meta2d on 1 column / ZT
#     MetaCycle (PB 20c)    meta2d on pseudobulk-of-20 replicates
#     MetaCycle (PB 50c)    meta2d on pseudobulk-of-50 replicates
# For the pseudobulk routes we time construction + inference separately and sum.
#
#   Rscript 05b_pseudobulk_timing.R aorta_tempo drosophila_braun
#
# Outputs:
#   results/<id>/timing/<id>_method_timings.csv   per cell type x method
#   results/timing_summary.csv                    pooled across datasets
#   figures/<id>_runtime_comparison.png           runtime by method
#   figures/runtime_comparison_all.png            pooled runtime figure
# =============================================================================

BENCH_ROOT <- getwd()
source(file.path(BENCH_ROOT, "config.R"))
source(file.path(BENCH_ROOT, "helpers", "pseudobulk.R"))
suppressPackageStartupMessages({
  library(SingleCellExperiment); library(MetaCycle)
  library(minpack.lm); library(future.apply)
  has_gg <- requireNamespace("ggplot2", quietly = TRUE)
})

# --- load TimeSCape sources (same as 04) -------------------------------------
for (f in c("estimate_phaseR.R", "run_timescape.R", "generate_heatmap.R")) {
  p <- file.path(TIMESCAPE_R_SRC, f)
  if (file.exists(p)) source(p)
}

args <- if (exists("BENCH_ARGS")) BENCH_ARGS else commandArgs(trailingOnly = TRUE)
ids  <- if (length(args)) args else names(sc_datasets())

# --- knobs -------------------------------------------------------------------
PB_SIZES    <- c(20L, 50L)     # cells pooled per pseudobulk sample
MAX_REP     <- 5L              # cap pseudobulk replicates per ZT
MIN_FRAC    <- 0.05            # gene detected in >= this frac of a cell type's cells
MIN_CELLS   <- 60L             # skip tiny cell types (can't form pseudobulks sensibly)
TIME_WORKERS  <- max(1L, parallel::detectCores())   # all cores for TimeSCape (its '-1 jobs' equivalent)
RUN_METACYCLE <- FALSE          # FALSE = re-time TimeSCape only; reuse prior MetaCycle rows (they can't parallelize)
P           <- if (OPT$period12) 12 else 24
MINPER      <- P - 4; MAXPER <- P + 4

elapsed <- function(expr) {        # returns list(sec=, value=)
  t0 <- Sys.time(); v <- force(expr)
  list(sec = as.numeric(difftime(Sys.time(), t0, units = "secs")), value = v)
}

# meta2d on a genes x samples matrix M with per-column ZT hours; returns
# list(sec=inference seconds, n_raw=, n_bh=).
run_meta2d_timed <- function(M, zt_hours, od) {
  dir.create(od, showWarnings = FALSE, recursive = TRUE)
  infile <- file.path(od, "input.csv")
  write_meta2d_input(M, zt_hours, infile)
  r <- tryCatch(elapsed(MetaCycle::meta2d(
    infile = infile, outdir = od, filestyle = "csv",
    timepoints = zt_hours, minper = MINPER, maxper = MAXPER,
    cycMethod = c("JTK", "LS"), outIntegration = "onlyIntegration",
    combinePvalue = "fisher", outputFile = TRUE, releaseNote = FALSE)),
    error = function(e) { message("    ! meta2d: ", conditionMessage(e)); list(sec = NA_real_) })
  res <- list.files(od, pattern = "meta2d_.*\\.(txt|csv)$", full.names = TRUE, ignore.case = TRUE)
  n_raw <- n_bh <- NA_integer_
  if (length(res)) {
    d <- if (grepl("\\.csv$", res[1], ignore.case = TRUE))
      data.table::fread(res[1]) else data.table::fread(res[1], sep = "\t")
    if ("meta2d_pvalue" %in% names(d)) n_raw <- sum(d$meta2d_pvalue <= 0.05, na.rm = TRUE)
    if ("meta2d_BH.Q"   %in% names(d)) n_bh  <- sum(d$`meta2d_BH.Q`  <= 0.05, na.rm = TRUE)
  }
  list(sec = r$sec, n_raw = n_raw, n_bh = n_bh)
}

all_rows <- list()
for (id in ids) {
  rds <- file.path(DIR_PREP, paste0(id, ".rds"))
  if (!file.exists(rds)) { message("skip ", id, " (no prepared object)"); next }
  message("\n== timing benchmark: ", id, " ==")
  sce  <- readRDS(rds)
  cnts <- SummarizedExperiment::assay(sce, "counts")
  zt   <- sce$ZT_hour; ct <- sce$CellType
  tmeta <- build_tmeta(sce, zt_col = "ZT_str")

  for (this_ct in sort(unique(ct))) {
    cols <- which(ct == this_ct)
    if (length(cols) < MIN_CELLS)              { message("  skip ", this_ct, " (<", MIN_CELLS, " cells)"); next }
    if (length(unique(zt[cols])) < 4)          { message("  skip ", this_ct, " (<4 ZT)");                 next }
    safe <- gsub("[^A-Za-z0-9_]+", "_", this_ct)
    message("  -- ", this_ct, " (", length(cols), " cells) --")

    # shared gene set: expressed in >= MIN_FRAC of this cell type's cells
    Cct  <- cnts[, cols, drop = FALSE]
    keep <- Matrix::rowMeans(Cct > 0) >= MIN_FRAC
    Cct  <- Cct[keep, , drop = FALSE]
    ztc  <- zt[cols]
    ng   <- nrow(Cct)

    tdir <- file.path(DIR_RESULTS, id, "timing", safe)
    dir.create(tdir, showWarnings = FALSE, recursive = TRUE)

    # ---- TimeSCape (single-cell) ----
    sce_ct <- SingleCellExperiment(
      assays  = list(counts = Cct),
      colData = S4Vectors::DataFrame(ZT_hour = ztc,
                                     ZT_str  = sprintf("ZT%02d", ztc),
                                     CellType = this_ct))
    ts <- tryCatch(elapsed(run_timescape(
            sce_ct, celltype_col = "CellType", zt_col = "ZT_str", tmeta = tmeta,
            period12 = OPT$period12, norm_str = OPT$norm_str, plot_heat = FALSE,
            outdir = file.path(tdir, "timescape"), n_workers = TIME_WORKERS)),
          error = function(e) { message("    ! TimeSCape: ", conditionMessage(e)); NULL })
    if (!is.null(ts)) {
      T1 <- if (length(ts$value)) ts$value[[1]]$T1 else NULL   # single cell type -> first (only) combo
      n_conf <- if (!is.null(T1)) sum(T1$pvalue < 0.05 & T1$pvalue_corr < 0.05, na.rm = TRUE) else NA
      all_rows[[length(all_rows)+1]] <- data.frame(
        dataset = id, CellType = this_ct, method = "TimeSCape (sc)",
        n_genes = ng, n_samples = length(cols),
        construct_s = 0, infer_s = round(ts$sec, 2), total_s = round(ts$sec, 2),
        n_hits = n_conf, hit_rule = "p<.05 & p_corr<.05", stringsAsFactors = FALSE)
    }

    if (RUN_METACYCLE) {
    # ---- MetaCycle (Mean ZT) ----
    cm <- elapsed({
      zts <- sort(unique(ztc))
      Xn  <- norm_cp10k_log1p(Cct)
      M   <- sapply(zts, function(z) Matrix::rowMeans(Xn[, ztc == z, drop = FALSE]))
      colnames(M) <- sprintf("ZT%02d", zts); list(M = as.matrix(M), zt = zts) })
    mz <- run_meta2d_timed(cm$value$M, cm$value$zt, file.path(tdir, "meta2d_mean_zt"))
    all_rows[[length(all_rows)+1]] <- data.frame(
      dataset = id, CellType = this_ct, method = "MetaCycle (Mean ZT)",
      n_genes = ng, n_samples = ncol(cm$value$M),
      construct_s = round(cm$sec, 2), infer_s = round(mz$sec, 2),
      total_s = round(cm$sec + mz$sec, 2), n_hits = mz$n_bh,
      hit_rule = "meta2d_BH.Q<.05", stringsAsFactors = FALSE)

    # ---- MetaCycle (PB 20c / PB 50c) ----
    for (nN in PB_SIZES) {
      cb <- elapsed(pseudobulk_replicates(Cct, ztc, n_cells = nN,
                                          max_rep = MAX_REP, seed = OPT$seed))
      mb <- run_meta2d_timed(cb$value$M, cb$value$zt,
                             file.path(tdir, paste0("meta2d_pb", nN)))
      all_rows[[length(all_rows)+1]] <- data.frame(
        dataset = id, CellType = this_ct, method = sprintf("MetaCycle (PB %dc)", nN),
        n_genes = ng, n_samples = ncol(cb$value$M),
        construct_s = round(cb$sec, 2), infer_s = round(mb$sec, 2),
        total_s = round(cb$sec + mb$sec, 2), n_hits = mb$n_bh,
        hit_rule = "meta2d_BH.Q<.05", stringsAsFactors = FALSE)
    }
    }  # end if (RUN_METACYCLE)
    if (RUN_METACYCLE) {
      message(sprintf("     TimeSCape %.1fs (w=%d) | MeanZT %.1fs | PB20 %.1fs | PB50 %.1fs",
        ifelse(is.null(ts), NA_real_, ts$sec), TIME_WORKERS, mz$sec,
        all_rows[[length(all_rows)-1]]$total_s, all_rows[[length(all_rows)]]$total_s))
    } else {
      message(sprintf("     TimeSCape %.1fs (w=%d) | MetaCycle skipped (reusing prior rows)",
        ifelse(is.null(ts), NA_real_, ts$sec), TIME_WORKERS))
    }
  }

  # per-dataset table
  rows_id <- do.call(rbind, Filter(function(r) r$dataset == id, all_rows))
  if (!is.null(rows_id)) {
    od <- file.path(DIR_RESULTS, id, "timing"); dir.create(od, FALSE, TRUE)
    data.table::fwrite(rows_id, file.path(od, paste0(id, "_method_timings.csv")))
  }
}

timings <- do.call(rbind, all_rows)
if (is.null(timings)) stop("no timings produced — check prepared objects / cell sizes.")
# When MetaCycle was skipped, keep the previously-timed MetaCycle rows and swap in
# the new (parallel) TimeSCape rows so the summary stays complete.
.summ <- file.path(DIR_RESULTS, "timing_summary.csv")
if (!RUN_METACYCLE && file.exists(.summ)) {
  prev <- data.table::fread(.summ)
  keep <- !(prev$method == "TimeSCape (sc)" & prev$dataset %in% unique(timings$dataset))
  timings <- as.data.frame(data.table::rbindlist(list(prev[keep], timings), fill = TRUE))
}
data.table::fwrite(timings, file.path(DIR_RESULTS, "timing_summary.csv"))
message("\nWrote results/timing_summary.csv (", nrow(timings), " rows)")

# ---- figures ----------------------------------------------------------------
if (has_gg) {
  library(ggplot2)
  PAL <- c("TimeSCape (sc)" = "#0072B2", "MetaCycle (Mean ZT)" = "#E69F00",
           "MetaCycle (PB 20c)" = "#D55E00", "MetaCycle (PB 50c)" = "#CC79A7")
  timings$method <- factor(timings$method, levels = names(PAL))
  mk <- function(df, ttl) ggplot(df, aes(method, total_s, fill = method)) +
      stat_summary(fun = mean, geom = "col", width = 0.7) +
      geom_jitter(width = 0.12, size = 1, alpha = 0.6) +
      scale_fill_manual(values = PAL, guide = "none") +
      labs(title = ttl, y = "wall-clock seconds (construct + infer)", x = NULL) +
      theme_bw(base_size = 12) +
      theme(axis.text.x = element_text(angle = 20, hjust = 1))
  for (id in unique(timings$dataset)) {
    ggsave(file.path(DIR_FIG, paste0(id, "_runtime_comparison.png")),
           mk(timings[timings$dataset == id, ], paste0("Runtime by method — ", id)),
           width = 7, height = 4.5, dpi = 300, bg = "white")
  }
  ggsave(file.path(DIR_FIG, "runtime_comparison_all.png"),
         mk(timings, "Runtime by method — all datasets") + facet_wrap(~dataset, scales = "free_y"),
         width = 10, height = 4.5, dpi = 300, bg = "white")
  message("Figures -> figures/<id>_runtime_comparison.png + runtime_comparison_all.png")
}
message("\nTiming benchmark complete.")
