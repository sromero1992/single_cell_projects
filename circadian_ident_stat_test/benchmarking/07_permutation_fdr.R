# =============================================================================
# 07_permutation_fdr.R  —  empirical FDR for the dual-criterion call
# =============================================================================
# Answers the #1 reviewer objection: "requiring F-test AND correlation both
# < 0.05 lowers the nominal false-positive rate, but what is the ACTUAL FDR?"
#
# Procedure (ZT-label shuffle null):
#   * Permute the ZT hour assigned to each cell (breaking any real time
#     structure) while keeping the cell-type composition and expression fixed.
#   * Re-run the TimeSCape dual test.
#   * Record how many genes pass BOTH tests under the null.
#   * Empirical FDR at threshold = mean(#null passes) / (#observed passes).
#
# Shuffling ZT LABELS (not cells) is the right null here: it destroys the
# time signal but preserves the within-timepoint dependence structure, so the
# empirical FDR it reports is honest about pseudoreplication. Per-gene q-values
# come from the pooled null p-value distribution.
#
#   Rscript 07_permutation_fdr.R scn_wen        # one dataset
# Heavy: cost ~ n_perm x (one TimeSCape run). Start with a subset of genes /
# one cell type; scale OPT$n_perm once it works.
# =============================================================================

BENCH_ROOT <- getwd()   # always the current working dir; setwd() to this folder first
source(file.path(BENCH_ROOT, "config.R"))
suppressPackageStartupMessages({
  library(SingleCellExperiment); library(minpack.lm); library(future.apply)
})
for (f in c("estimate_phaseR.R","run_timescape.R","generate_heatmap.R"))
  source(file.path(TIMESCAPE_R_SRC, f))

args <- if (exists("BENCH_ARGS")) BENCH_ARGS else commandArgs(trailingOnly = TRUE)
ids  <- if (length(args)) args else PRACTICAL_MIN[PRACTICAL_MIN %in% names(sc_datasets())]

# Count genes passing BOTH raw tests, per cell type, for a given ZT vector.
count_dual_pass <- function(sce, zt_str, tmeta) {
  sce$ZT_str  <- zt_str
  sce$ZT_hour <- tmeta$ZT_times[match(zt_str, tmeta$zt_str)]
  res <- run_timescape(sce, celltype_col = "CellType", zt_col = "ZT_str",
                       tmeta = tmeta, period12 = OPT$period12,
                       norm_str = OPT$norm_str, plot_heat = FALSE,
                       outdir = tempfile("perm_"), n_workers = OPT$n_workers)
  # return the pooled vector of "both-pass" indicators and their p-products
  do.call(rbind, lapply(names(res), function(ct) {
    T1 <- res[[ct]]$T1; if (is.null(T1) || !nrow(T1)) return(NULL)
    data.frame(CellType = ct, Genes = T1$Genes,
               pass = OPT$ts_call(T1, OPT$alpha),
               pmin = pmax(T1$pvalue, T1$pvalue_corr))  # conjunction p = max
  }))
}

for (id in ids) {
  rds <- file.path(DIR_PREP, paste0(id, ".rds"))
  if (!file.exists(rds)) { message("skip ", id); next }
  message("\n== empirical FDR: ", id, " (", OPT$n_perm, " permutations) ==")
  set.seed(OPT$seed)
  sce   <- readRDS(rds)
  tmeta <- build_tmeta(sce, zt_col = "ZT_str")

  obs <- count_dual_pass(sce, sce$ZT_str, tmeta)
  n_obs <- sum(obs$pass, na.rm = TRUE)

  # null: shuffle ZT labels across cells WITHIN each cell type
  null_counts <- integer(OPT$n_perm); null_p <- c()
  for (p in seq_len(OPT$n_perm)) {
    zt_perm <- sce$ZT_str
    for (ct in unique(sce$CellType)) {
      idx <- which(sce$CellType == ct)
      zt_perm[idx] <- sample(sce$ZT_str[idx])
    }
    np <- count_dual_pass(sce, zt_perm, tmeta)
    null_counts[p] <- sum(np$pass, na.rm = TRUE)
    null_p <- c(null_p, np$pmin)
    if (p %% 25 == 0) message("   ", p, "/", OPT$n_perm,
                              "  null passes so far (mean): ",
                              round(mean(null_counts[seq_len(p)]), 1))
  }

  emp_fdr <- mean(null_counts) / max(1, n_obs)
  # per-gene q: fraction of null conjunction-p <= observed conjunction-p
  obs$q_emp <- vapply(obs$pmin, function(t) mean(null_p <= t, na.rm = TRUE), numeric(1))

  out <- file.path(DIR_RESULTS, id, "empirical_fdr"); dir.create(out, TRUE, TRUE)
  data.table::fwrite(obs, file.path(out, "per_gene_emp_q.csv"))
  saveRDS(list(id = id, n_obs = n_obs, null_counts = null_counts,
               emp_fdr = emp_fdr, n_perm = OPT$n_perm),
          file.path(out, "emp_fdr_summary.rds"))
  message(sprintf("  observed dual-pass genes: %d | mean null: %.1f | empirical FDR: %.3f",
                  n_obs, mean(null_counts), emp_fdr))
}
message("\nEmpirical FDR complete -> results/<id>/empirical_fdr/")
