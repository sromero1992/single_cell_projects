# =============================================================================
# 09_summarize_and_figures.R  —  collate metrics + benchmark figures
# =============================================================================
# Pulls together the outputs of 04-08 into:
#   results/benchmark_master_table.csv   one row per (dataset, cell type, metric)
#   figures/*.pdf                         the figures for the paper
# Figures use a colorblind-safe palette and render legibly in grayscale.
# =============================================================================

BENCH_ROOT <- getwd()   # always the current working dir; setwd() to this folder first
source(file.path(BENCH_ROOT, "config.R"))
suppressPackageStartupMessages({ library(ggplot2) })

# colorblind-safe (Okabe-Ito subset)
PAL <- c("TimeSCape (sc)" = "#0072B2", "pseudobulk meta2d" = "#E69F00",
         "Braun subsample" = "#009E73", "bulk (truth)" = "#555555")
theme_set(theme_bw(base_size = 11) +
          theme(panel.grid.minor = element_blank(),
                legend.position = "top", legend.title = element_blank()))

read_if <- function(p) if (file.exists(p)) data.table::fread(p) else NULL

# ---- 1. Concordance with real bulk (06) -------------------------------------
conc <- read_if(file.path(DIR_RESULTS, "concordance_summary.csv"))
if (!is.null(conc) && "method" %in% names(conc)) {
  p1 <- ggplot(conc, aes(dataset, jaccard, fill = method)) +
    geom_col(position = position_dodge(0.8), width = 0.7) +
    scale_fill_manual(values = PAL) +
    labs(title = "Agreement with real bulk rhythm calls",
         y = "Jaccard vs bulk meta2d hits", x = NULL)
  ggsave(file.path(DIR_FIG, "fig_bulk_concordance.pdf"), p1, width = 7, height = 4)
  message("  fig_bulk_concordance.pdf")
}

# ---- 2. Empirical FDR (07): observed vs null dual-pass counts ----------------
fdr_rows <- list()
for (id in names(sc_datasets())) {
  s <- file.path(DIR_RESULTS, id, "empirical_fdr", "emp_fdr_summary.rds")
  if (!file.exists(s)) next
  x <- readRDS(s)
  fdr_rows[[id]] <- data.frame(dataset = id, observed = x$n_obs,
                               null_mean = mean(x$null_counts),
                               emp_fdr = x$emp_fdr)
}
if (length(fdr_rows)) {
  fdr <- do.call(rbind, fdr_rows)
  data.table::fwrite(fdr, file.path(DIR_RESULTS, "empirical_fdr_summary.csv"))
  fl <- rbind(data.frame(dataset = fdr$dataset, count = fdr$observed, kind = "observed"),
              data.frame(dataset = fdr$dataset, count = fdr$null_mean, kind = "null (shuffled ZT)"))
  p2 <- ggplot(fl, aes(dataset, count, fill = kind)) +
    geom_col(position = position_dodge(0.8), width = 0.7) +
    scale_fill_manual(values = c("observed" = "#0072B2", "null (shuffled ZT)" = "#999999")) +
    labs(title = "Dual-criterion calls: observed vs ZT-shuffled null",
         y = "genes passing both tests", x = NULL)
  ggsave(file.path(DIR_FIG, "fig_empirical_fdr.pdf"), p2, width = 7, height = 4)
  message("  fig_empirical_fdr.pdf   (empirical FDR per dataset in the master table)")
}

# ---- 3. TimeSCape vs Braun (08) ---------------------------------------------
braun_rows <- list()
for (id in names(sc_datasets())) {
  f <- file.path(DIR_RESULTS, id, "braun", "braun_vs_timescape_summary.csv")
  b <- read_if(f); if (!is.null(b) && "CellType" %in% names(b)) braun_rows[[id]] <- b
}
if (length(braun_rows)) {
  br <- do.call(rbind, braun_rows)
  data.table::fwrite(br, file.path(DIR_RESULTS, "braun_summary.csv"))
  if (all(c("ts_clock_recall","braun_clock_recall") %in% names(br))) {
    cl <- rbind(
      data.frame(lab = paste(br$dataset, br$CellType), recall = br$ts_clock_recall,   method = "TimeSCape (sc)"),
      data.frame(lab = paste(br$dataset, br$CellType), recall = br$braun_clock_recall, method = "Braun subsample"))
    p3 <- ggplot(cl, aes(lab, recall, fill = method)) +
      geom_col(position = position_dodge(0.8), width = 0.7) +
      scale_fill_manual(values = PAL) + coord_flip() +
      labs(title = "Core-clock gene recovery", y = "fraction of clock panel recovered", x = NULL)
    ggsave(file.path(DIR_FIG, "fig_clock_recovery.pdf"), p3, width = 7,
           height = 0.4 * nrow(br) + 2)
    message("  fig_clock_recovery.pdf")
  }
}

# ---- 4. Master table ---------------------------------------------------------
master <- Filter(Negate(is.null), list(
  concordance   = conc,
  empirical_fdr = if (length(fdr_rows)) do.call(rbind, fdr_rows) else NULL,
  braun         = if (length(braun_rows)) do.call(rbind, braun_rows) else NULL))
saveRDS(master, file.path(DIR_RESULTS, "benchmark_master.rds"))
message("\nSummary complete. Tables in results/, figures in figures/.")
message("If a section is empty, run the corresponding upstream script (04-08) first.")
