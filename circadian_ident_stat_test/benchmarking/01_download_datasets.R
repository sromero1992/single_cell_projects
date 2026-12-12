# =============================================================================
# 01_download_datasets.R  —  fetch all benchmark datasets from GEO
# =============================================================================
# Usage:
#   Rscript 01_download_datasets.R              # all datasets
#   Rscript 01_download_datasets.R min          # only the practical-minimum set
#   Rscript 01_download_datasets.R GSE157504 GSE117295   # specific ids/accessions
#
# Downloads raw supplementary files (single-cell) or series matrices (bulk)
# into data/raw/<id>/. Nothing is transformed here — see 02/03 for that.
# GEO can be slow / occasionally drop connections; re-running resumes (already
# downloaded datasets are skipped unless overwrite = TRUE).
# =============================================================================

BENCH_ROOT <- getwd()   # always the current working dir; setwd() to this folder first
source(file.path(BENCH_ROOT, "config.R"))
source(file.path(BENCH_ROOT, "helpers", "geo_utils.R"))

args <- if (exists("BENCH_ARGS")) BENCH_ARGS else commandArgs(trailingOnly = TRUE)

# Resolve which datasets to fetch -------------------------------------------
select_datasets <- function(args) {
  if (length(args) == 0)               return(sc_datasets())   # active sc only (Drosophila; aorta is external)
  if (length(args) == 1 && args == "min") return(DATASETS[PRACTICAL_MIN])
  # else: match by id or by GSE accession
  keep <- Filter(function(d) d$id %in% args | (!is.na(d$gse) & d$gse %in% args),
                 DATASETS)
  if (!length(keep)) stop("No datasets matched: ", paste(args, collapse = ", "))
  keep
}
sel <- select_datasets(args)
message("Downloading ", length(sel), " dataset(s): ",
        paste(names(sel), collapse = ", "))

manifest <- list()
for (d in sel) {
  message("\n== ", d$id, "  (", d$gse, ", ", d$status, ") ==")
  if (isTRUE(d$external)) { message("  external dataset (supplied manually as h5ad); skipping GEO download."); next }
  if (is.na(d$gse)) { message("  no GEO accession; fetch manually — see README."); next }
  path <- tryCatch({
    if (d$kind == "sc") geo_download(d$gse, d$id)
    else                geo_series_matrix(d$gse, d$id)
  }, error = function(e) { message("  ! ", conditionMessage(e)); NA })
  manifest[[d$id]] <- list(id = d$id, gse = d$gse, kind = d$kind,
                           status = d$status, path = path,
                           when = as.character(Sys.time()))
}

jsonlite::write_json(manifest,
  file.path(DIR_LOG, "download_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
message("\nManifest written to logs/download_manifest.json")
message("Next: inspect data/raw/<id>/ then run 02_prepare_singlecell.R / 03_prepare_bulk.R")
