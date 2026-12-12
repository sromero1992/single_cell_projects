# =============================================================================
# helpers/harmonic_subsample.R  —  Braun comparator (Xu/Braun 2024), faithful
# =============================================================================
# Re-implements the rhythm-detection procedure DESCRIBED in Xu, Ma, Abruzzi &
# Braun (J Biol Rhythms 2024). No public code accompanies the paper, so this
# follows the paper's written method:
#   * primary call: harmonic (cosinor) regression on ALL cells (their detector),
#   * reliability : split the cells at each timepoint 50/50, repeat n_split
#     times, and require the gene to be detected (p<alpha) in BOTH halves.
# The authors' exact code, if released, can replace this behind the same
# harmonic_braun_matrix() interface and 08 picks it up unchanged.
# =============================================================================

# Harmonic regression of one gene: y = m + a*cos(wt) + b*sin(wt) via OLS.
# Returns amplitude, acrophase (hour of PEAK), and the model F-test p-value.
harmonic_fit_one <- function(y, t, period = 24) {
  w   <- 2 * pi / period
  X   <- cbind(1, cos(w * t), sin(w * t))
  fit <- tryCatch(stats::lm.fit(X, y), error = function(e) NULL)
  if (is.null(fit)) return(c(amp = NA, acro = NA, p = NA))
  cf   <- fit$coefficients
  yhat <- X %*% cf
  rss1 <- sum((y - yhat)^2); rss0 <- sum((y - mean(y))^2)
  n <- length(y); d1 <- 2; d2 <- n - 3
  if (d2 <= 0 || rss1 <= 0) return(c(amp = NA, acro = NA, p = NA))
  F <- ((rss0 - rss1) / d1) / (rss1 / d2)
  p <- stats::pf(F, d1, d2, lower.tail = FALSE)
  amp  <- sqrt(cf[2]^2 + cf[3]^2)
  acro <- (atan2(cf[3], cf[2]) / w) %% period   # peak of a*cos+b*sin at atan2(b,a)/w
  c(amp = unname(amp), acro = unname(acro), p = unname(p))
}

# Faithful Braun procedure across one cell-type matrix (genes x cells).
# Braun call = BH(p_full) < alpha AND reliability >= 0.5.
harmonic_braun_matrix <- function(X, t, period = 24, n_split = 10L,
                                  alpha = 0.05, seed = 1L) {
  set.seed(seed)
  tps <- sort(unique(t)); ng <- nrow(X)
  full <- t(vapply(seq_len(ng),
                   function(g) harmonic_fit_one(as.numeric(X[g, ]), t, period), numeric(3)))
  both <- matrix(0L, ng, n_split)
  for (s in seq_len(n_split)) {
    idxA <- unlist(lapply(tps, function(z) { pool <- which(t == z)
      if (length(pool) < 2) pool else sample(pool, floor(length(pool) / 2)) }))
    inA <- rep(FALSE, length(t)); inA[idxA] <- TRUE
    if (length(unique(t[inA])) < 4 || length(unique(t[!inA])) < 4) next
    pA <- vapply(seq_len(ng), function(g) harmonic_fit_one(as.numeric(X[g, inA]),  t[inA],  period)["p"], numeric(1))
    pB <- vapply(seq_len(ng), function(g) harmonic_fit_one(as.numeric(X[g, !inA]), t[!inA], period)["p"], numeric(1))
    both[, s] <- as.integer(pA < alpha & pB < alpha)
  }
  df <- data.frame(Genes = rownames(X), amp = full[, 1], acrophase = full[, 2],
                   p_full = full[, 3], reliability = rowMeans(both, na.rm = TRUE),
                   row.names = NULL)
  df$p_adj <- p.adjust(df$p_full, method = "BH")
  df
}

# Back-compat alias so older callers still work.
harmonic_subsample_matrix <- function(X, t, period = 24, n_cells = NULL,
                                      n_sub = NULL, alpha = 0.05, seed = 1L, ...) {
  harmonic_braun_matrix(X, t, period = period, alpha = alpha, seed = seed)
}
