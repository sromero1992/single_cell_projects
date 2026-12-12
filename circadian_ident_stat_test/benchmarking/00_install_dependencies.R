# =============================================================================
# 00_install_dependencies.R  —  one-time environment setup
# =============================================================================
# Installs every CRAN + Bioconductor package the benchmark scripts use.
# Safe to re-run: already-installed packages are skipped.
#   Rscript 00_install_dependencies.R
# =============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_pkgs <- c(
  "minpack.lm",     # TimeSCape cosinor fit (Levenberg-Marquardt)
  "future.apply",   # TimeSCape parallel gene-block fitting
  "MetaCycle",      # meta2d: JTK_CYCLE + Lomb-Scargle + ARSER baselines
  "pheatmap",       # TimeSCape heatmaps
  "ggplot2", "patchwork", "scales",  # summary figures (09)
  "data.table",     # fast IO for large expression matrices
  "Matrix",         # sparse matrices
  "R.utils",        # gunzip of GEO supplementary files
  "jsonlite"        # run manifest
)

bioc_pkgs <- c(
  "GEOquery",              # GEO series + supplementary download
  "SingleCellExperiment",  # object model used by TimeSCape
  "SummarizedExperiment",
  "Seurat"                 # single-cell object construction (optional but common)
)

# Optional baselines — nice to have, not required. RAIN and rain-family tests
# strengthen the pseudobulk comparison but the suite runs without them.
bioc_optional <- c("rain")

install_if_missing <- function(pkgs, installer) {
  todo <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(todo)) {
    message("Installing: ", paste(todo, collapse = ", "))
    installer(todo)
  } else {
    message("All present: ", paste(pkgs, collapse = ", "))
  }
}

# CRAN --------------------------------------------------------------------------
install_if_missing(cran_pkgs, function(p) install.packages(p))

# Bioconductor ------------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
install_if_missing(bioc_pkgs,     function(p) BiocManager::install(p, update = FALSE, ask = FALSE))
install_if_missing(bioc_optional, function(p)
  tryCatch(BiocManager::install(p, update = FALSE, ask = FALSE),
           error = function(e) message("  (optional) ", p, " skipped: ", conditionMessage(e))))

# Report ------------------------------------------------------------------------
message("\n=== Dependency check ===")
for (p in c(cran_pkgs, bioc_pkgs, bioc_optional)) {
  ok <- requireNamespace(p, quietly = TRUE)
  message(sprintf("  [%s] %s", if (ok) "ok " else "MISS", p))
}
message("\nDone. If any MISS remain, install them manually before continuing.")
