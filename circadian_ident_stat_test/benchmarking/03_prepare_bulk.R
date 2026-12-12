# =============================================================================
# 03_prepare_bulk.R  —  standardize matched bulk time courses
# =============================================================================
# Produces data/prepared/<id>_bulk.rds = list(expr = genes x samples matrix,
# zt = integer ZT/CT hour per sample, gene = symbols). These feed the bulk
# meta2d baseline (05) and the bulk-vs-pseudobulk concordance (06).
# =============================================================================

source(file.path(dirname(sys.frame(1)$ofile %||% "."), "config.R"))
`%||%` <- function(a, b) if (is.null(a)) b else a
source(file.path(BENCH_ROOT, "helpers", "geo_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
sel  <- if (length(args)) DATASETS[intersect(args, names(DATASETS))] else bulk_datasets()
sel  <- Filter(function(d) d$kind == "bulk", sel)

# Pull expression + phenotype out of a getGEO series-matrix object.
from_series_matrix <- function(d) {
  rds <- file.path(DIR_RAW, d$id, paste0(d$id, "_getGEO.rds"))
  if (!file.exists(rds)) stop("series matrix not found for ", d$id, " — run 01 first.")
  g <- readRDS(rds); if (is.list(g)) g <- g[[1]]
  expr <- Biobase::exprs(g)
  pdat <- Biobase::pData(g)
  # ZT from title/characteristics; edit the pattern if the series encodes time
  # differently (e.g. "time: 6 hr").
  lab  <- apply(pdat[, intersect(c("title", grep("characteristics", names(pdat),
                 value = TRUE)), names(pdat)), drop = FALSE], 1, paste, collapse = " ")
  zt   <- parse_zt(lab)
  # map probes -> gene symbols if a symbol column is present in featureData
  fd   <- Biobase::fData(g)
  symcol <- grep("symbol", names(fd), ignore.case = TRUE, value = TRUE)[1]
  gene <- if (!is.na(symcol)) as.character(fd[[symcol]]) else rownames(expr)
  list(expr = expr, zt = zt, gene = gene, pheno = pdat)
}

for (d in sel) {
  message("\n== preparing bulk ", d$id, " ==")
  out <- file.path(DIR_PREP, paste0(d$id, "_bulk.rds"))
  ok <- tryCatch({
    b <- from_series_matrix(d)
    if (all(is.na(b$zt)))
      warning("  ZT could not be parsed for ", d$id,
              " — inspect pheno and set b$zt manually before saving.")
    saveRDS(b, out)
    message(sprintf("  saved %s  (%d features x %d samples, ZT: %s)",
                    basename(out), nrow(b$expr), ncol(b$expr),
                    paste(sort(unique(b$zt)), collapse = ",")))
    TRUE
  }, error = function(e) { message("  ! ", conditionMessage(e)); FALSE })
}

message("\nBulk objects in data/prepared/. Next: 04 (TimeSCape) then 05/06.")
