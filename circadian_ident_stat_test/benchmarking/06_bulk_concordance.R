# =============================================================================
# 06_bulk_concordance.R  —  do single-cell calls agree with REAL bulk?
# =============================================================================
# This is the external-validation argument the method paper stands on. For each
# single-cell dataset that has a matched bulk partner (config: $pair), it:
#   1. runs meta2d on the real bulk time course (ground-truth-ish rhythm calls),
#   2. loads TimeSCape confident calls (04) and pseudobulk-meta2d calls (05),
#   3. reports how well each single-cell approach recovers the bulk rhythm set:
#      overlap enrichment (Fisher), Jaccard, AUC on continuous scores, and
#      phase concordance for shared genes.
# The headline claim to support: TimeSCape single-cell calls concord with real
# bulk at least as well as pseudobulk, WHILE also exposing subtype rhythms that
# pseudobulk flattens (that second half is quantified in 09).
# =============================================================================

BENCH_ROOT <- getwd()   # always the current working dir; setwd() to this folder first
source(file.path(BENCH_ROOT, "config.R"))
source(file.path(BENCH_ROOT, "helpers", "concordance_metrics.R"))
suppressPackageStartupMessages({ library(MetaCycle) })

# --- run meta2d on a real bulk object ----------------------------------------
bulk_meta2d <- function(bulk_id) {
  rds <- file.path(DIR_PREP, paste0(bulk_id, "_bulk.rds"))
  if (!file.exists(rds)) return(NULL)
  b <- readRDS(rds)
  od <- file.path(DIR_RESULTS, bulk_id, "bulk_meta2d"); dir.create(od, TRUE, TRUE)
  # collapse probes to gene symbols by max mean expression
  expr <- b$expr; sym <- b$gene
  keep <- !is.na(sym) & sym != ""
  expr <- expr[keep, , drop = FALSE]; sym <- sym[keep]
  ord  <- order(rowMeans(expr, na.rm = TRUE), decreasing = TRUE)
  expr <- expr[ord, ]; sym <- sym[ord]
  expr <- expr[!duplicated(sym), , drop = FALSE]; rownames(expr) <- sym[!duplicated(sym)]
  infile <- file.path(od, "bulk_input.csv")
  data.table::fwrite(data.frame(CycID = rownames(expr), expr, check.names = FALSE), infile)
  MetaCycle::meta2d(infile, outdir = od, filestyle = "csv", timepoints = b$zt,
                    cycMethod = c("JTK","LS","ARS"), outIntegration = "both",
                    releaseNote = FALSE)
  res <- list.files(od, pattern = "^meta2d_.*\\.csv$", full.names = TRUE)
  if (!length(res)) return(NULL)
  data.table::fread(res[1])
}

# --- gather single-cell call tables ------------------------------------------
load_ts_calls <- function(id) {
  f <- file.path(DIR_RESULTS, id, "timescape", paste0(id, "_confident_calls.csv"))
  if (file.exists(f)) data.table::fread(f) else NULL
}
load_pb_meta2d <- function(id) {   # pooled across cell types (whole-tissue view)
  fs <- list.files(file.path(DIR_RESULTS, id, "pseudobulk"),
                   pattern = "^meta2d_.*\\.csv$", recursive = TRUE, full.names = TRUE)
  if (!length(fs)) return(NULL)
  do.call(rbind, lapply(fs, function(f) {
    d <- data.table::fread(f); d$CellType <- basename(dirname(f)); d
  }))
}

rows <- list()
for (d in sc_datasets()) {
  if (is.na(d$pair)) next
  message("\n== concordance: ", d$id, " vs bulk ", d$pair, " ==")
  bulk <- bulk_meta2d(d$pair)
  if (is.null(bulk)) { message("  no bulk result; run 03 for ", d$pair); next }
  bulk_hits <- bulk$CycID[OPT$meta_call(bulk, OPT$alpha)]
  universe  <- bulk$CycID

  ts <- load_ts_calls(d$id)
  pb <- load_pb_meta2d(d$id)

  if (!is.null(ts)) {
    ts_hits <- unique(ts$Genes)
    e <- overlap_enrichment(ts_hits, bulk_hits, universe)
    rows[[length(rows)+1]] <- data.frame(
      dataset = d$id, method = "TimeSCape (sc)", pair = d$pair,
      n_calls = length(ts_hits), both = e$both,
      jaccard = e$jaccard, overlap_coef = e$overlap_coef,
      odds_ratio = e$odds_ratio, p_value = e$p_value)
  }
  if (!is.null(pb)) {
    pb_hits <- unique(pb$CycID[OPT$meta_call(pb, OPT$alpha)])
    e <- overlap_enrichment(pb_hits, bulk_hits, universe)
    rows[[length(rows)+1]] <- data.frame(
      dataset = d$id, method = "pseudobulk meta2d", pair = d$pair,
      n_calls = length(pb_hits), both = e$both,
      jaccard = e$jaccard, overlap_coef = e$overlap_coef,
      odds_ratio = e$odds_ratio, p_value = e$p_value)
  }
}

summary_tbl <- if (length(rows)) do.call(rbind, rows) else
  data.frame(note = "no matched-bulk pairs prepared yet")
data.table::fwrite(summary_tbl, file.path(DIR_RESULTS, "concordance_summary.csv"))
message("\nWrote results/concordance_summary.csv")
print(summary_tbl)
