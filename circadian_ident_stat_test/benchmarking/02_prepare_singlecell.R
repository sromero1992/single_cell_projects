# =============================================================================
# 02_prepare_singlecell.R  —  standardize each sc dataset into an SCE
# =============================================================================
# Output: data/prepared/<id>.rds = SingleCellExperiment with colData columns
#   ZT_hour, ZT_str, CellType, sample.
#
# Cell typing:
#   * If DATASETS[[id]]$annot is set (a study-provided label table), it is
#     downloaded/read and mapped onto cells by ID; unmatched cells are dropped.
#   * Otherwise every cell is labeled "all" (whole-tissue). TimeSCape still runs;
#     it just isn't subtype-resolved. Add an $annot spec in config.R, or fill the
#     marker-based block below, to get subtypes.
# =============================================================================

BENCH_ROOT <- getwd()   # always the current working dir; setwd() to this folder first
source(file.path(BENCH_ROOT, "config.R"))
source(file.path(BENCH_ROOT, "helpers", "geo_utils.R"))
suppressPackageStartupMessages({ library(SingleCellExperiment) })

args <- if (exists("BENCH_ARGS")) BENCH_ARGS else commandArgs(trailingOnly = TRUE)
sel  <- if (length(args)) DATASETS[intersect(args, names(DATASETS))] else sc_datasets()
sel  <- Filter(function(d) d$kind == "sc", sel)

build_matrix <- function(d) {
  raw <- file.path(DIR_RAW, d$id)
  files <- list.files(raw, recursive = TRUE, full.names = TRUE)
  if (!length(files)) stop("nothing downloaded for ", d$id, " — run 01 first.")
  switch(d$loader,
    percell_csv     = load_percell_csvs(raw),
    generic_10x     = load_10x_dirs(raw),
    generic_h5      = load_h5(grep("\\.h5$", files, value = TRUE)[1]),
    generic_matrix  = {
      mm <- grep("matrix\\.mtx", files, value = TRUE)
      if (length(mm)) load_10x_dirs(raw)
      else load_dense_matrix(grep("\\.(csv|tsv|txt)(\\.gz)?$", files, value = TRUE)[1])
    },
    stop("loader '", d$loader, "' for ", d$id, " needs a bespoke implementation.")
  )
}

attach_zt <- function(X) {
  samp <- attr(X, "sample")
  if (is.null(samp)) samp <- sub("\\|.*$", "", colnames(X))
  list(zt = parse_zt(samp), sample = samp, cellid = attr(X, "cellid"))
}

# Map a study annotation table onto cells; returns per-cell labels (NA if unmatched).
apply_annotation <- function(d, cellid) {
  ann <- read_annotation(d$annot, DIR_RAW, d$id)
  norm <- function(x) tolower(sub("^X", "", x))         # GEO cols carry an 'X' prefix; ignore case
  lab  <- ann$label[match(norm(cellid), norm(ann$id))]
  message(sprintf("  annotation: matched %d / %d cells across %d cell types",
                  sum(!is.na(lab)), length(cellid), length(unique(lab[!is.na(lab)]))))
  lab
}

for (d in sel) {
  if (isTRUE(d$external)) { message("skip ", d$id, " (external h5ad — use 02b_prepare_aorta.R)"); next }
  message("\n== preparing ", d$id, " ==")
  out <- file.path(DIR_PREP, paste0(d$id, ".rds"))
  ok <- tryCatch({
    X <- build_matrix(d)
    z <- attach_zt(X)
    keep <- !is.na(z$zt)
    if (!any(keep)) stop("could not parse any ZT from sample labels — set them manually.")
    X <- X[, keep, drop = FALSE]
    z$zt <- z$zt[keep]; z$sample <- z$sample[keep]
    if (!is.null(z$cellid)) z$cellid <- z$cellid[keep]

    # ---- CELL TYPE ----------------------------------------------------------
    if (!is.null(d$annot) && !is.null(z$cellid)) {
      cell_type <- apply_annotation(d, z$cellid)
      keep2 <- !is.na(cell_type)                        # drop cells the study left unlabeled
      X <- X[, keep2, drop = FALSE]
      z$zt <- z$zt[keep2]; z$sample <- z$sample[keep2]; cell_type <- cell_type[keep2]
    } else {
      # No annotation configured -> whole-tissue. To annotate by markers instead,
      # run a Seurat cluster pass here and assign labels from the source paper.
      cell_type <- rep("all", ncol(X))
    }
    # ------------------------------------------------------------------------

    sce <- make_sce(X, z$zt, cell_type = cell_type, sample = z$sample)
    saveRDS(sce, out)
    message(sprintf("  saved %s  (%d genes x %d cells, ZT: %s, cell types: %d)",
                    basename(out), nrow(sce), ncol(sce),
                    paste(sort(unique(z$zt)), collapse = ","), length(unique(cell_type))))
    TRUE
  }, error = function(e) { message("  ! ", conditionMessage(e)); FALSE })
}

message("\nPrepared objects in data/prepared/. Next: 04_run_timescape.R")
