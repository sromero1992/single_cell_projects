#!/usr/bin/env Rscript
# =============================================================================
# simulate_replicate_cells.R
# Simulate single-cell circadian data WITH biological replicates (animals),
# then demonstrate bootstrap_rhythm() (cell mode and replicate mode).
#
# Design knobs let you recreate the hard case you care about:
#   * cells_per_animal small (5-20)  -> rare T-cell-subtype scenario
#   * sigma_rep > 0                   -> real animal-to-animal variability
#   * sigma_cell large                -> noisy single cells
#
# Run from codes/:   Rscript bootstrap_demo/simulate_replicate_cells.R
# =============================================================================
suppressPackageStartupMessages({
  library(Matrix); library(SingleCellExperiment)
})
# Source the package functions directly (no install needed)
PKG <- "circadian_ident_stat_test/TimeSCape_R/R"
for (f in c("estimate_phaseR.R", "run_timescape.R", "bootstrap_rhythm.R"))
  source(file.path(PKG, f))

# -----------------------------------------------------------------------------
# Simulator: returns an SCE (counts) + a truth table.
# -----------------------------------------------------------------------------
simulate_sc_circadian <- function(
    n_rhythmic       = 150L,
    n_flat           = 150L,
    zts              = c(0, 6, 12, 18),   # timepoints (hours)
    n_animals        = 3L,                # biological replicates per timepoint
    cells_per_animal = 60L,               # <- set 5-20 to mimic rare subtypes
    amp              = 1.0,               # log-space amplitude (rhythmic genes)
    base_mean        = 2.0,               # baseline log-expression
    sigma_cell       = 1.0,               # within-animal cell noise SD
    sigma_rep        = 0.3,               # between-animal baseline SD
    period           = 24,
    seed             = 1L) {
  set.seed(seed)
  ng         <- n_rhythmic + n_flat
  gene_amp   <- c(rep(amp, n_rhythmic), rep(0, n_flat))
  gene_phase <- c(runif(n_rhythmic, 0, period), rep(0, n_flat))
  gene_base  <- rnorm(ng, base_mean, 0.3)
  gene_names <- c(sprintf("rhy_%03d",  seq_len(n_rhythmic)),
                  sprintf("flat_%03d", seq_len(n_flat)))

  # cell table: (timepoint, animal)
  cell_zt <- integer(0); cell_animal <- character(0)
  for (t in zts) for (a in seq_len(n_animals)) {
    cell_zt     <- c(cell_zt, rep(t, cells_per_animal))
    cell_animal <- c(cell_animal, rep(sprintf("ZT%02d_A%d", t, a), cells_per_animal))
  }
  nc      <- length(cell_zt)
  animals <- unique(cell_animal)
  a_off   <- setNames(rnorm(length(animals), 0, sigma_rep), animals)  # per-animal baseline

  # counts ~ Poisson(exp(baseline + rhythm + animal_offset + cell_noise))
  counts <- matrix(0L, ng, nc, dimnames = list(gene_names, NULL))
  for (g in seq_len(ng)) {
    signal <- gene_amp[g] * cos(2 * pi * (cell_zt - gene_phase[g]) / period)
    mu_log <- gene_base[g] + signal + a_off[cell_animal] + rnorm(nc, 0, sigma_cell)
    counts[g, ] <- rpois(nc, exp(mu_log))
  }

  sce <- SingleCellExperiment(
    assays  = list(counts = as(counts, "CsparseMatrix")),
    colData = S4Vectors::DataFrame(
      ZT_hour  = cell_zt,
      ZT_str   = sprintf("ZT%02d", cell_zt),
      animal   = cell_animal,
      CellType = "sim"))
  truth <- data.frame(gene = gene_names,
                      is_rhythmic = gene_amp > 0,
                      true_amp = gene_amp, true_phase = gene_phase,
                      stringsAsFactors = FALSE)
  list(sce = sce, truth = truth)
}

# -----------------------------------------------------------------------------
# Demo
# -----------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  cat("\n== Simulating (3 animals x 4 ZT, 60 cells/animal, moderate noise) ==\n")
  sim   <- simulate_sc_circadian(cells_per_animal = 60L, sigma_cell = 1.0, sigma_rep = 0.3)
  sce   <- sim$sce; truth <- sim$truth
  tmeta <- build_tmeta(sce, zt_col = "ZT_str")

  cat("\n-- CELL-mode bootstrap (no replicate labels needed) --\n")
  bc <- bootstrap_rhythm(sce, celltype = "sim", celltype_col = "CellType",
                         zt_col = "ZT_str", tmeta = tmeta, B = 200L, verbose = FALSE)
  bc <- merge(bc, truth, by = "gene")

  covers <- with(bc[bc$is_rhythmic, ], {
    lo <- phase_ci_lo; hi <- phase_ci_hi; tp <- true_phase
    ifelse(lo <= hi, tp >= lo & tp <= hi, tp >= lo | tp <= hi)  # wrap-aware
  })
  cat(sprintf("  rhythmic genes: phase CI covers truth in %.0f%% (target ~95%%)\n",
              100 * mean(covers, na.rm = TRUE)))
  cat(sprintf("  rhythmic median phase_stability = %.2f ; flat = %.2f  (1=tight,0=random)\n",
              median(bc$phase_stability[bc$is_rhythmic],  na.rm = TRUE),
              median(bc$phase_stability[!bc$is_rhythmic], na.rm = TRUE)))
  cat(sprintf("  reproducibility (boot_frac_sig): rhythmic %.2f vs flat %.2f\n",
              median(bc$boot_frac_sig[bc$is_rhythmic],  na.rm = TRUE),
              median(bc$boot_frac_sig[!bc$is_rhythmic], na.rm = TRUE)))

  cat("\n-- REPLICATE-mode bootstrap (resample animals) --\n")
  br <- bootstrap_rhythm(sce, celltype = "sim", celltype_col = "CellType",
                         zt_col = "ZT_str", replicate_col = "animal",
                         tmeta = tmeta, B = 200L, verbose = FALSE)
  br <- merge(br, truth, by = "gene")
  cat(sprintf("  rhythmic median phase_sd_h = %.2f h (replicate) ; stability = %.2f\n",
              median(br$phase_sd_h[br$is_rhythmic], na.rm = TRUE),
              median(br$phase_stability[br$is_rhythmic], na.rm = TRUE)))

  cat("\n== Rare-subtype stress test (10 cells/animal) ==\n")
  sim2 <- simulate_sc_circadian(cells_per_animal = 10L, sigma_cell = 1.0, sigma_rep = 0.3)
  t2   <- build_tmeta(sim2$sce, zt_col = "ZT_str")
  b2   <- bootstrap_rhythm(sim2$sce, "sim", "CellType", "ZT_str",
                           tmeta = t2, B = 200L, verbose = FALSE)
  b2   <- merge(b2, sim2$truth, by = "gene")
  cat(sprintf("  rhythmic phase_sd_h: 60 cells=%.2f h  vs  10 cells=%.2f h  (wider = honest)\n",
              median(br$phase_sd_h[br$is_rhythmic], na.rm = TRUE),
              median(b2$phase_sd_h[b2$is_rhythmic], na.rm = TRUE)))
  cat("\nDone. Tweak cells_per_animal / sigma_cell / sigma_rep to explore.\n")
}
