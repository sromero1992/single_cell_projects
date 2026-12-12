# =============================================================================
# helpers/concordance_metrics.R  —  agreement between rhythm-call sets
# =============================================================================
# Used by 06 (single-cell vs matched bulk) and 09 (summary). All functions take
# gene-level significance and return interpretable, reportable numbers.
# =============================================================================

# ---- Set-overlap metrics -----------------------------------------------------
jaccard <- function(a, b) {
  a <- unique(a); b <- unique(b)
  if (length(union(a, b)) == 0) return(NA_real_)
  length(intersect(a, b)) / length(union(a, b))
}

overlap_coef <- function(a, b) {           # Szymkiewicz-Simpson
  a <- unique(a); b <- unique(b)
  d <- min(length(a), length(b)); if (d == 0) return(NA_real_)
  length(intersect(a, b)) / d
}

# Fisher's exact test that two call-sets overlap more than chance, given the
# shared gene universe. Returns odds ratio + p-value.
overlap_enrichment <- function(sc_hits, bulk_hits, universe) {
  sc   <- intersect(sc_hits,   universe)
  bulk <- intersect(bulk_hits, universe)
  a <- length(intersect(sc, bulk))              # both
  b <- length(setdiff(sc, bulk))                # sc only
  c <- length(setdiff(bulk, sc))                # bulk only
  d <- length(universe) - a - b - c             # neither
  ft <- fisher.test(matrix(c(a, b, c, d), 2), alternative = "greater")
  list(both = a, sc_only = b, bulk_only = c, neither = d,
       odds_ratio = unname(ft$estimate), p_value = ft$p.value,
       jaccard = jaccard(sc, bulk), overlap_coef = overlap_coef(sc, bulk))
}

# ---- Ranking agreement (uses continuous evidence, not just the 0.05 cut) -----
# AUC: how well the single-cell score ranks genes that ARE rhythmic in bulk
# above those that are not. Wilcoxon/Mann-Whitney formulation, no extra deps.
auc_scores <- function(score, is_positive) {
  ok <- is.finite(score) & !is.na(is_positive)
  score <- score[ok]; is_positive <- as.logical(is_positive[ok])
  n_pos <- sum(is_positive); n_neg <- sum(!is_positive)
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  r <- rank(score)
  (sum(r[is_positive]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}

# Phase concordance: circular correlation of acrophase estimates for the genes
# called rhythmic by BOTH methods. Expects hours in [0, period).
circular_phase_corr <- function(phase_a, phase_b, period = 24) {
  ta <- 2 * pi * phase_a / period
  tb <- 2 * pi * phase_b / period
  ma <- atan2(mean(sin(ta)), mean(cos(ta)))
  mb <- atan2(mean(sin(tb)), mean(cos(tb)))
  num <- sum(sin(ta - ma) * sin(tb - mb))
  den <- sqrt(sum(sin(ta - ma)^2) * sum(sin(tb - mb)^2))
  if (den == 0) NA_real_ else num / den
}

# Median absolute phase difference (hours, wrapped to <= period/2).
median_phase_diff <- function(phase_a, phase_b, period = 24) {
  d <- abs(phase_a - phase_b) %% period
  d <- pmin(d, period - d)
  median(d, na.rm = TRUE)
}
