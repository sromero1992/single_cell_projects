# =============================================================================
# helpers/pseudobulk.R  —  aggregate single cells to per-(celltype, ZT) means
# =============================================================================
# This is the aggregation that bulk detectors (MetaCycle/JTK/RAIN) require to
# enter the single-cell setting. It is deliberately the SAME per-ZT mean that
# TimeSCape's secondary correlation test uses, so the pseudobulk baseline and
# TimeSCape see identical group-level input — a fair head-to-head.
# =============================================================================

suppressPackageStartupMessages({ library(Matrix) })

# Library-size normalize (CP10k + log1p) to match TimeSCape's default norm.
norm_cp10k_log1p <- function(counts) {
  cs <- Matrix::colSums(counts); cs[cs == 0] <- 1
  X  <- Matrix::t(Matrix::t(counts) * (1e4 / cs))
  log1p(X)
}

# Return a list, one element per cell type, each a genes x ZT matrix of mean
# normalized expression. `zt` is the per-cell integer ZT hour; `ct` the
# per-cell cell-type label. Cell types with < min_tp ZT points are dropped.
pseudobulk_means <- function(counts, zt, ct, min_tp = 4L, already_norm = FALSE) {
  X <- if (already_norm) counts else norm_cp10k_log1p(counts)
  out <- list()
  for (this_ct in sort(unique(ct))) {
    cols <- which(ct == this_ct)
    zts  <- sort(unique(zt[cols]))
    if (length(zts) < min_tp) next
    M <- sapply(zts, function(z) {
      cc <- cols[zt[cols] == z]
      Matrix::rowMeans(X[, cc, drop = FALSE])
    })
    colnames(M) <- sprintf("ZT%02d", zts)
    out[[this_ct]] <- as.matrix(M)
  }
  out
}

# Write a pseudobulk cell-type matrix to the MetaCycle input format:
# first column = gene id, remaining columns = timepoints (in hours order).
write_meta2d_input <- function(M, zt_hours, path) {
  df <- data.frame(CycID = rownames(M), M, check.names = FALSE)
  data.table::fwrite(df, path)
  invisible(path)
}

# -----------------------------------------------------------------------------
# Pseudobulk-of-N-cells REPLICATES — the "modern" aggregation people run before
# a bulk detector: for each ZT, draw non-overlapping groups of `n_cells` and sum
# their counts into replicate pseudobulk profiles, then CP10k+log1p. Produces a
# genes x (ZT * replicate) matrix with replicate timepoints (ZT shared within a
# timepoint), which MetaCycle/JTK accept directly.
#   counts  : genes x cells for ONE cell type (raw counts)
#   zt_cols : per-cell integer ZT hour (length = ncol(counts))
#   n_cells : cells pooled per pseudobulk sample (e.g. 20, 50)
#   max_rep : cap on replicates per ZT
# Returns list(M = genes x samples normalized matrix, zt = per-column ZT hour).
# -----------------------------------------------------------------------------
pseudobulk_replicates <- function(counts, zt_cols, n_cells, max_rep = 5L, seed = 1L) {
  set.seed(seed)
  zts  <- sort(unique(zt_cols))
  cols <- list(); labs <- character(0); zth <- integer(0)
  for (z in zts) {
    idx <- which(zt_cols == z)
    if (length(idx) < n_cells) {
      groups <- list(idx)                                   # too few: one pool of all
    } else {
      idx  <- sample(idx)
      ngrp <- min(max_rep, floor(length(idx) / n_cells))
      groups <- split(idx[seq_len(ngrp * n_cells)], rep(seq_len(ngrp), each = n_cells))
    }
    for (gi in seq_along(groups)) {
      cols[[length(cols) + 1]] <- Matrix::rowSums(counts[, groups[[gi]], drop = FALSE])
      labs <- c(labs, sprintf("ZT%02d_r%d", z, gi)); zth <- c(zth, z)
    }
  }
  M <- do.call(cbind, cols); rownames(M) <- rownames(counts); colnames(M) <- labs
  list(M = as.matrix(norm_cp10k_log1p(Matrix::Matrix(M, sparse = TRUE))), zt = zth)
}
