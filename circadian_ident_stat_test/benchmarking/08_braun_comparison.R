# =============================================================================
# 08_braun_comparison.R  —  head-to-head vs harmonic regression + subsampling
# =============================================================================
# Runs the closest prior art (Xu/Braun 2024 style; helpers/harmonic_subsample.R)
# on the SAME per-cell-type matrices TimeSCape sees, and compares:
#   * call-set overlap (Jaccard, both-called count),
#   * clock-gene recovery (does each method recover CLOCK_GENES?),
#   * phase agreement on shared calls,
#   * runtime.
# Primary dataset: GSE157504 (the Drosophila set Braun used) so the comparison
# is on their home turf. Also runnable on any prepared sc dataset.
#
#   Rscript 08_braun_comparison.R drosophila_braun
# =============================================================================

source(file.path(dirname(sys.frame(1)$ofile %||% "."), "config.R"))
`%||%` <- function(a, b) if (is.null(a)) b else a
source(file.path(BENCH_ROOT, "helpers", "harmonic_subsample.R"))
source(file.path(BENCH_ROOT, "helpers", "concordance_metrics.R"))
source(file.path(BENCH_ROOT, "helpers", "pseudobulk.R"))
suppressPackageStartupMessages({ library(SingleCellExperiment) })

args <- commandArgs(trailingOnly = TRUE)
ids  <- if (length(args)) args else "drosophila_braun"

for (id in ids) {
  rds <- file.path(DIR_PREP, paste0(id, ".rds"))
  if (!file.exists(rds)) { message("skip ", id, " (run 01/02 first)"); next }
  message("\n== Braun-style comparison: ", id, " ==")
  sce  <- readRDS(rds)
  cnts <- SummarizedExperiment::assay(sce, "counts")
  Xln  <- norm_cp10k_log1p(cnts)          # same normalization TimeSCape uses
  zt   <- sce$ZT_hour
  ct   <- sce$CellType
  period <- if (OPT$period12) 12 else 24

  # TimeSCape confident calls (from 04) for this dataset
  ts_f <- file.path(DIR_RESULTS, id, "timescape", paste0(id, "_confident_calls.csv"))
  ts   <- if (file.exists(ts_f)) data.table::fread(ts_f) else NULL
  if (is.null(ts)) message("  (run 04 first for a full comparison; doing Braun side only)")

  out <- file.path(DIR_RESULTS, id, "braun"); dir.create(out, TRUE, TRUE)
  safe <- function(x) gsub("[^[:alnum:]_]", "_", trimws(x))          # match run_timescape dir names
  # organism-appropriate core-clock panel (config CLOCK_GENES is mouse)
  clock_set <- if (grepl("Drosophila", DATASETS[[id]]$organism, ignore.case = TRUE))
    c("per","tim","Clk","cyc","vri","Pdp1","cry","cwo","sgg","tim") else CLOCK_GENES
  ci <- function(x) toupper(x)
  ts_safe <- if (!is.null(ts)) safe(ts$CellType) else character(0)
  rows <- list()
  for (this_ct in sort(unique(ct))) {
    cols <- which(ct == this_ct)
    if (length(unique(zt[cols])) < 4) next
    Xc <- Xln[, cols, drop = FALSE]; tc <- zt[cols]
    # keep genes expressed in a reasonable fraction to bound runtime
    keep <- Matrix::rowMeans(Xc > 0) >= 0.05
    Xc <- as.matrix(Xc[keep, , drop = FALSE])

    t0 <- proc.time()["elapsed"]
    hb <- harmonic_braun_matrix(Xc, tc, period = period, n_split = 10L,
                                alpha = OPT$alpha, seed = OPT$seed)
    dt <- unname(proc.time()["elapsed"] - t0)
    data.table::fwrite(hb, file.path(out, paste0(safe(this_ct), "_harmonic_subsample.csv")))

    braun_hits <- hb$Genes[hb$p_adj < OPT$alpha & hb$reliability >= 0.5]
    ts_ct   <- if (!is.null(ts)) ts[ts_safe == safe(this_ct), , drop = FALSE] else NULL
    ts_hits <- if (!is.null(ts_ct)) ts_ct$Genes else character(0)

    # gene-overlap + phase agreement on the shared calls (period fixed at 24h,
    # so "period predicted" == acrophase; compare TimeSCape vs Braun acrophase)
    shared <- intersect(ts_hits, braun_hits)
    if (length(shared) >= 3 && !is.null(ts_ct)) {
      ts_ph <- ts_ct$Acrophase[match(shared, ts_ct$Genes)]
      br_ph <- hb$acrophase[match(shared, hb$Genes)]
      mpd <- median_phase_diff(ts_ph, br_ph, period)     # hours, wrapped
      pcc <- circular_phase_corr(ts_ph, br_ph, period)   # circular correlation
    } else { mpd <- NA_real_; pcc <- NA_real_ }

    rows[[length(rows)+1]] <- data.frame(
      dataset = id, CellType = this_ct, n_genes = nrow(Xc),
      timescape_calls = length(ts_hits), braun_calls = length(braun_hits),
      both = length(shared),
      jaccard = round(jaccard(ts_hits, braun_hits), 3),
      overlap_coef = round(overlap_coef(ts_hits, braun_hits), 3),
      median_phase_diff_h = round(mpd, 2),
      phase_circ_corr = round(pcc, 3),
      ts_clock_recall    = round(mean(ci(clock_set) %in% ci(ts_hits)), 3),
      braun_clock_recall = round(mean(ci(clock_set) %in% ci(braun_hits)), 3),
      braun_runtime_s = round(dt, 1))
  }
  tbl <- if (length(rows)) do.call(rbind, rows) else data.frame(note = "no eligible cell types")
  data.table::fwrite(tbl, file.path(out, "braun_vs_timescape_summary.csv"))
  print(tbl)
}
message("\nBraun comparison complete -> results/<id>/braun/")
