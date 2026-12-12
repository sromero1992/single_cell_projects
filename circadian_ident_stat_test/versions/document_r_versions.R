#!/usr/bin/env Rscript
# ============================================================================
# document_r_versions.R
# Document the R and R-package versions used by TimeSCape (core + pathway +
# benchmarking). Run from the repository ROOT, in the R installation you used:
#
#     Rscript codes/versions/document_r_versions.R
#
# Writes into codes/versions/ :
#   r_package_versions.csv   package, version, installed
#   r_sessionInfo.txt        full sessionInfo() (loaded-namespace versions)
# ============================================================================

out_dir <- "codes/versions"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Packages to document -------------------------------------------------------
pkgs <- c(
  # core TimeSCape (R implementation + GUI)
  "SingleCellExperiment", "Seurat", "minpack.lm", "future", "future.apply",
  "pheatmap", "ggplot2", "rhandsontable", "shiny", "bslib", "shinyFiles",
  # pathway module
  "msigdbr", "clusterProfiler", "AUCell", "BiocParallel",
  "igraph", "ggraph", "cowplot", "openxlsx",
  # benchmarking / comparators / utilities
  "MetaCycle", "data.table", "Matrix", "parallel", "stats", "grid", "grDevices"
)
pkgs <- sort(unique(pkgs))

get_ver <- function(p)
  tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)

ver <- vapply(pkgs, get_ver, character(1))
df  <- data.frame(package = pkgs,
                  version = unname(ver),
                  installed = !is.na(ver),
                  stringsAsFactors = FALSE)

# R, platform, Bioconductor --------------------------------------------------
rver <- paste(R.version$major, R.version$minor, sep = ".")
bioc <- tryCatch(as.character(BiocManager::version()),
                 error = function(e) NA_character_)
meta <- data.frame(
  package   = c("R", "platform", "Bioconductor"),
  version   = c(rver, R.version$platform, bioc),
  installed = c(TRUE, TRUE, !is.na(bioc)),
  stringsAsFactors = FALSE
)

out <- rbind(meta, df)
csv_path <- file.path(out_dir, "r_package_versions.csv")
write.csv(out, csv_path, row.names = FALSE)

# Full sessionInfo (after attaching what is installed; failures ignored) -----
si_path <- file.path(out_dir, "r_sessionInfo.txt")
sink(si_path)
cat("Generated:", format(Sys.time()), "\n\n")
for (p in c("TimeSCapeR", "Seurat", "SingleCellExperiment", "ggplot2",
            "clusterProfiler", "AUCell", "MetaCycle"))
  suppressWarnings(suppressMessages(
    try(require(p, character.only = TRUE, quietly = TRUE), silent = TRUE)))
print(sessionInfo())
sink()

cat("Wrote:\n  ", csv_path, "\n  ", si_path, "\n\n", sep = "")
print(out, row.names = FALSE)
