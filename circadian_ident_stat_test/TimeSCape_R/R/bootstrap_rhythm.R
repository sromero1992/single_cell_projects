# =============================================================================
# bootstrap_rhythm.R  -  Optional bootstrap stability / replicate-aware test.
#
# This is an OPT-IN companion to run_timescape(). The default pipeline (F-test
# only) is untouched and remains the ultra-cheap, laptop-friendly mode. Call
# this afterwards on a shortlist of candidate genes to add a robustness layer:
#   * phase/amplitude confidence intervals,
#   * a phase-stability score (circular concentration, 0..1),
#   * a bootstrap p-value (median across resamples) and reproducibility
#     fraction (how often the gene stays significant).
#
# Two modes, chosen automatically:
#   * cell mode (default, no replicate_col): resample CELLS within each
#     timepoint with replacement. Needs nothing extra - works on any dataset.
#   * replicate mode (replicate_col given): resample ANIMALS (clusters) within
#     each timepoint - the true biological-replicate bootstrap.
# The point estimate always pools cells within a timepoint (no tiny per-animal
# bins), so rare cell types stay usable; the replicate labels only drive the
# resampling that quantifies uncertainty.
# =============================================================================

.circ_summary <- function(ph, period, conf_level) {
  th <- 2 * pi * (ph %% period) / period
  th <- th[is.finite(th)]
  if (length(th) < 2L)
    return(c(mean = NA_real_, sd_h = NA_real_, lo = NA_real_, hi = NA_real_, Rbar = NA_real_))
  C <- mean(cos(th)); S <- mean(sin(th)); Rbar <- sqrt(C^2 + S^2)
  mu <- atan2(S, C) %% (2 * pi)
  sd_rad <- sqrt(-2 * log(min(max(Rbar, 1e-8), 1)))
  dev <- ((th - mu + pi) %% (2 * pi)) - pi
  a <- (1 - conf_level) / 2
  q <- stats::quantile(dev, c(a, 1 - a), names = FALSE, na.rm = TRUE)
  h <- period / (2 * pi)
  c(mean = (mu * h) %% period, sd_h = sd_rad * h,
    lo = ((mu + q[1]) * h) %% period, hi = ((mu + q[2]) * h) %% period, Rbar = Rbar)
}

#' Bootstrap stability and replicate-aware rhythmicity (optional)
#'
#' Adds a robustness layer on top of \code{run_timescape()}'s F-test. Resamples
#' cells (default) or biological replicates (if \code{replicate_col} is given)
#' within each timepoint, refits the same cosinor each time, and summarises the
#' spread of phase and amplitude. Intended for a shortlist of candidate genes.
#'
#' @param obj            SingleCellExperiment or Seurat object.
#' @param celltype       Cell-type label to analyse (value in \code{celltype_col}).
#' @param celltype_col   colData/meta column holding cell-type labels.
#' @param zt_col         colData/meta column holding ZT labels (matched to tmeta).
#' @param genes          Character vector of genes to test. Default NULL = all
#'                       genes (expensive; pass your significant shortlist).
#' @param replicate_col  Optional column of biological-replicate (animal/sample)
#'                       labels. If supplied, bootstrap resamples replicates
#'                       (cluster bootstrap); otherwise resamples cells.
#' @param tmeta          tmeta mapping (as from build_tmeta); auto-built if NULL.
#' @param B              Number of bootstrap resamples (200-500 typical).
#' @param period12       TRUE for 12 h period, FALSE (default) for 24 h.
#' @param norm_str       "lib_size" (default), "logcounts", or "none".
#' @param conf_level     Confidence level for intervals (default 0.95).
#' @param alpha          Significance threshold for the reproducibility fraction.
#' @param seed           RNG seed.
#' @param verbose        Print progress.
#'
#' @return A data.frame, one row per gene: gene, mode, n_boot, phase_mean_h,
#'   phase_sd_h, phase_ci_lo, phase_ci_hi, phase_stability (0..1), amp_ci_lo,
#'   amp_med, amp_ci_hi, boot_pval_median, boot_frac_sig.
#' @export
bootstrap_rhythm <- function(obj, celltype, celltype_col, zt_col,
                             genes = NULL, replicate_col = NULL, tmeta = NULL,
                             B = 200L, period12 = FALSE, norm_str = "lib_size",
                             conf_level = 0.95, alpha = 0.05, seed = 1L,
                             verbose = TRUE) {
  stopifnot(B >= 2L)
  set.seed(seed)
  period <- if (period12) 12 else 24
  mode   <- if (is.null(replicate_col)) "cell" else "replicate"

  meta <- .get_meta(obj)
  ct_mask <- as.character(meta[[celltype_col]]) == as.character(celltype)
  if (!any(ct_mask)) stop("No cells for celltype '", celltype, "'.")
  if (is.null(tmeta)) tmeta <- build_tmeta(obj, zt_col)
  zt_num <- tmeta$ZT_times[match(as.character(meta[[zt_col]][ct_mask]), tmeta$zt_str)]
  rep_lab <- if (mode == "replicate")
    as.character(meta[[replicate_col]][ct_mask]) else NULL

  # -- expression for this cell type; normalise on FULL library size ----------
  Xc <- .get_matrix(obj, use_normalized = (norm_str == "logcounts"))[, ct_mask, drop = FALSE]
  gene_names <- rownames(Xc)
  if (is.null(genes)) {
    genes <- gene_names
    if (verbose) message("genes = NULL: testing all ", length(genes),
                         " genes (pass a shortlist to cut cost).")
  }
  gi <- which(gene_names %in% genes)
  if (!length(gi)) stop("None of `genes` found in the object.")
  if (norm_str == "lib_size") {
    cs <- Matrix::colSums(Xc); cs[cs == 0] <- 1
    Xn <- log1p(as.matrix(Xc[gi, , drop = FALSE]) * rep(1e4 / cs, each = length(gi)))
  } else {
    Xn <- as.matrix(Xc[gi, , drop = FALSE])
  }
  rownames(Xn) <- gene_names[gi]
  rm(Xc); gc(verbose = FALSE)

  zts <- sort(unique(zt_num[!is.na(zt_num)]))
  if (length(zts) < 4L) stop("Fewer than 4 timepoints; cannot fit cosinor.")
  cells_by_zt <- lapply(zts, function(z) which(zt_num == z))
  reps_by_zt  <- if (mode == "replicate")
    lapply(zts, function(z) split(which(zt_num == z), rep_lab[zt_num == z])) else NULL

  ng  <- nrow(Xn)
  Pha <- matrix(NA_real_, B, ng); Amp <- matrix(NA_real_, B, ng); Pv <- matrix(NA_real_, B, ng)

  for (b in seq_len(B)) {
    samp <- vector("list", length(zts))
    for (k in seq_along(zts)) {
      if (mode == "cell") {
        idx <- cells_by_zt[[k]]
        samp[[k]] <- if (length(idx)) sample(idx, length(idx), replace = TRUE) else idx
      } else {
        an <- reps_by_zt[[k]]
        samp[[k]] <- if (length(an))
          unlist(an[sample(seq_along(an), length(an), replace = TRUE)], use.names = FALSE)
          else integer(0)
      }
    }
    for (g in seq_len(ng)) {
      Xg  <- lapply(seq_along(zts), function(k) Xn[g, samp[[k]]])
      fit <- estimate_phaseR(Xg, zts, period12, "Ftest")
      Pha[b, g] <- fit$acrophase; Amp[b, g] <- fit$amp; Pv[b, g] <- fit$p_value
    }
    if (verbose && b %% max(1L, B %/% 10L) == 0L) message(sprintf("  bootstrap %d/%d", b, B))
  }

  cs_list <- lapply(seq_len(ng), function(g) .circ_summary(Pha[, g], period, conf_level))
  pick    <- function(nm) vapply(cs_list, function(x) unname(x[nm]), numeric(1))
  ampq    <- t(apply(Amp, 2, function(a) {
    a <- a[is.finite(a)]
    if (length(a) >= 2L) stats::quantile(a, c((1 - conf_level) / 2, .5, 1 - (1 - conf_level) / 2),
                                         names = FALSE) else c(NA, NA, NA) }))
  data.frame(
    gene            = rownames(Xn),
    mode            = mode,
    n_boot          = B,
    phase_mean_h    = pick("mean"),
    phase_sd_h      = pick("sd_h"),
    phase_ci_lo     = pick("lo"),
    phase_ci_hi     = pick("hi"),
    phase_stability = pick("Rbar"),                 # circular concentration, 0..1
    amp_ci_lo       = ampq[, 1],
    amp_med         = ampq[, 2],
    amp_ci_hi       = ampq[, 3],
    boot_pval_median = apply(Pv, 2, stats::median, na.rm = TRUE),
    boot_frac_sig    = apply(Pv, 2, function(p) mean(p < alpha, na.rm = TRUE)),
    stringsAsFactors = FALSE, row.names = NULL)
}
