# =============================================================================
# helpers/geo_utils.R  —  robust GEO download + generic object loaders
# =============================================================================
# Downloading is inherently dataset-specific because GEO supplementary files
# come in many shapes (10x mtx triplets, .h5, dense csv/tsv, per-sample files,
# series matrices for bulk). These helpers cover the common cases and fail
# loudly with a clear message when a dataset needs a bespoke loader.
# =============================================================================

suppressPackageStartupMessages({
  library(GEOquery)
  library(Matrix)
})

# ---- Download every supplementary file for a GSE into DIR_RAW/<id> -----------
geo_download <- function(gse, id, dest_root = DIR_RAW, overwrite = FALSE) {
  dest <- file.path(dest_root, id)
  dir.create(dest, showWarnings = FALSE, recursive = TRUE)
  have <- list.files(dest, recursive = TRUE)
  if (length(have) && !overwrite) {
    message(sprintf("  [%s] %d files already present in %s (skip; overwrite=TRUE to force)",
                    id, length(have), dest))
    return(invisible(dest))
  }
  message(sprintf("  [%s] downloading supplementary files for %s ...", id, gse))
  tryCatch(GEOquery::getGEOSuppFiles(gse, baseDir = dest, makeDirectory = TRUE),
           error = function(e) message("    ! supp download failed: ", conditionMessage(e)))
  tars <- list.files(dest, pattern = "\\.tar$", recursive = TRUE, full.names = TRUE)
  for (t in tars) tryCatch(untar(t, exdir = dirname(t)),
                           error = function(e) message("    ! untar failed: ", t))
  message(sprintf("  [%s] done -> %s", id, dest))
  invisible(dest)
}

# ---- Download a bulk series matrix + supplementary counts --------------------
# Returns the destination PATH (a string), never a GEO object — the caller
# stores this in the download manifest, which is serialized to JSON.
geo_series_matrix <- function(gse, id, dest_root = DIR_RAW) {
  dest <- file.path(dest_root, id); dir.create(dest, showWarnings = FALSE, recursive = TRUE)
  # Download the series-matrix file DIRECTLY (no getGEO parsing -> avoids the
  # "No method for S4 class:ExpressionSet" GEOquery/data.table crash). We only
  # need the file on disk; 03 parses it with parse_series_matrix().
  stub   <- paste0(substr(gse, 1, nchar(gse) - 3), "nnn")
  smfile <- file.path(dest, paste0(gse, "_series_matrix.txt.gz"))
  if (!file.exists(smfile)) {
    url <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/%s_series_matrix.txt.gz",
                   stub, gse, gse)
    message(sprintf("  [%s] downloading series matrix ...", id))
    tryCatch(utils::download.file(url, smfile, mode = "wb", quiet = TRUE),
             error = function(e) message("    ! series matrix download failed: ", conditionMessage(e)))
  } else {
    message(sprintf("  [%s] series matrix already present.", id))
  }
  # Supplementary files: where RNA-seq count tables live (microarray series
  # instead carry the table inside the series matrix, handled in 03).
  message(sprintf("  [%s] fetching supplementary files ...", id))
  tryCatch(GEOquery::getGEOSuppFiles(gse, baseDir = dest, makeDirectory = TRUE),
           error = function(e) message("    (no supplementary files: ", conditionMessage(e), ")"))
  tars <- list.files(dest, pattern = "\\.tar$", recursive = TRUE, full.names = TRUE)
  for (t in tars) tryCatch(untar(t, exdir = dirname(t)), error = function(e) NULL)
  message(sprintf("  [%s] done -> %s", id, dest))
  invisible(dest)
}

# ---- Manual series-matrix parser (robust to the getGEO/data.table clash) -----
# Returns list(expr = genes x samples matrix or NULL, meta = named list of
# per-sample metadata vectors). RNA-seq series usually have expr = NULL (their
# counts are a supplementary table); microarray series carry expr here.
parse_series_matrix <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path) else file(path)
  lines <- readLines(con, warn = FALSE); close(con)
  strip <- function(x) gsub('^"|"$', '', x)
  meta <- list()
  for (i in grep("^!Sample_", lines)) {
    parts <- strsplit(lines[i], "\t")[[1]]
    key   <- sub("^!", "", parts[1]); vals <- strip(parts[-1])
    if (key %in% names(meta)) key <- paste0(key, "__", sum(startsWith(names(meta), key)) + 1)
    meta[[key]] <- vals
  }
  beg <- grep("^!series_matrix_table_begin", lines)
  end <- grep("^!series_matrix_table_end",   lines)
  expr <- NULL
  if (length(beg) && length(end) && end > beg + 1) {
    tab <- tryCatch(utils::read.table(text = lines[(beg + 1):(end - 1)], header = TRUE,
                    sep = "\t", quote = '"', comment.char = "", check.names = FALSE,
                    stringsAsFactors = FALSE), error = function(e) NULL)
    if (!is.null(tab) && ncol(tab) > 1) {
      rn <- tab[[1]]; expr <- as.matrix(tab[, -1, drop = FALSE]); rownames(expr) <- rn
    }
  }
  list(expr = expr, meta = meta)
}

# ---- Generic single-cell loaders --> genes x cells dgCMatrix ------------------
# Each loader sets attr(X, "sample") to a per-cell tag from which ZT is parsed.

# Per-sample dense CSV/TSV files, one file per timepoint (or per replicate),
# with the ZT/CT hour encoded in the FILE NAME (e.g. GSM..._CT02_...csv.gz).
# Genes in rows (first column = gene id), cells in columns. Files are cbind-ed.
load_percell_csvs <- function(raw_dir) {
  files <- list.files(raw_dir, pattern = "\\.(csv|tsv|txt)(\\.gz)?$",
                      recursive = TRUE, full.names = TRUE)
  files <- files[!grepl("series_matrix|\\.tar$", files)]
  if (!length(files)) stop("no per-sample csv/tsv found under ", raw_dir)
  mats <- list(); samp <- character(0); cellid <- character(0)
  for (f in files) {
    tag <- regmatches(basename(f), regexpr("(?i)(ZT|CT)[ _]?[0-9]{1,3}", basename(f), perl = TRUE))
    if (length(tag) == 0 || is.na(tag[1]) || tag[1] == "") next   # no time token -> skip
    m <- tryCatch(load_dense_matrix(f),
                  error = function(e) { message("   ! skip ", basename(f), ": ", conditionMessage(e)); NULL })
    if (is.null(m) || ncol(m) == 0) next
    tag  <- toupper(gsub("[ _]", "", tag[1]))
    orig <- colnames(m)                       # ORIGINAL cell IDs (needed to match annotations)
    colnames(m) <- make.unique(orig)          # keep valid/unique colnames
    mats[[f]] <- m
    samp   <- c(samp,   rep(tag, ncol(m)))
    cellid <- c(cellid, orig)                 # parallel vector of raw IDs
    message(sprintf("   + %-45s %6d genes x %5d cells  [%s]", basename(f), nrow(m), ncol(m), tag))
  }
  if (!length(mats)) stop("no usable per-sample matrices in ", raw_dir)
  X <- merge_by_rownames(mats)
  attr(X, "sample") <- samp      # per-cell timepoint tag  -> ZT
  attr(X, "cellid") <- cellid    # per-cell raw ID         -> annotation matching
  X
}

# Read a per-cell annotation table (id -> cell type) for a dataset. `annot` is
# the DATASETS[[id]]$annot spec: list(url= or path=, id_col=, label_col=).
read_annotation <- function(annot, dest_root, id) {
  path <- annot$path
  if (is.null(path) && !is.null(annot$url)) {
    path <- file.path(dest_root, id, "annotation.csv")
    if (!file.exists(path))
      tryCatch(utils::download.file(annot$url, path, quiet = TRUE, mode = "wb"),
               error = function(e) message("   ! annotation download failed: ", conditionMessage(e)))
  }
  if (is.null(path) || !file.exists(path)) stop("annotation file not available for ", id)
  df <- data.table::fread(path, header = TRUE)          # force header (first col name is blank)
  if (is.na(names(df)[1]) || names(df)[1] == "") data.table::setnames(df, 1, "cell_id")
  idcol <- if (is.numeric(annot$id_col)) names(df)[annot$id_col] else annot$id_col
  if (!(annot$label_col %in% names(df)))
    stop("annotation label column '", annot$label_col, "' not found. Columns: ",
         paste(names(df), collapse = ", "))
  data.frame(id    = as.character(df[[idcol]]),
             label = as.character(df[[annot$label_col]]), stringsAsFactors = FALSE)
}

# 10x mtx triplet directories (one or more, cbind-ed).
load_10x_dirs <- function(raw_dir) {
  mtx <- list.files(raw_dir, pattern = "matrix\\.mtx(\\.gz)?$", recursive = TRUE, full.names = TRUE)
  if (!length(mtx)) stop("No matrix.mtx found under ", raw_dir,
                         " — this dataset likely needs a bespoke loader.")
  mats <- list(); samp <- character(0)
  for (m in mtx) {
    d <- dirname(m)
    mat <- tryCatch(Seurat::Read10X(d), error = function(e) readMM_triplet(d))
    if (is.list(mat)) mat <- mat[[1]]
    colnames(mat) <- paste0(basename(d), "|", colnames(mat))
    mats[[d]] <- mat; samp <- c(samp, rep(basename(d), ncol(mat)))
  }
  X <- merge_by_rownames(mats); attr(X, "sample") <- samp; X
}

readMM_triplet <- function(d) {
  f_mtx  <- list.files(d, pattern = "matrix\\.mtx(\\.gz)?$",   full.names = TRUE)[1]
  f_feat <- list.files(d, pattern = "(features|genes)\\.tsv(\\.gz)?$", full.names = TRUE)[1]
  f_bc   <- list.files(d, pattern = "barcodes\\.tsv(\\.gz)?$", full.names = TRUE)[1]
  X <- Matrix::readMM(f_mtx)
  feat <- data.table::fread(f_feat, header = FALSE); bc <- data.table::fread(f_bc, header = FALSE)
  rownames(X) <- make.unique(as.character(feat[[min(2, ncol(feat))]]))
  colnames(X) <- as.character(bc[[1]])
  as(X, "CsparseMatrix")
}

# Dense matrix csv/tsv(.gz): genes in rows (first column = gene id), cols = cells.
load_dense_matrix <- function(path) {
  dt <- data.table::fread(path)
  genes <- dt[[1]]; dt[[1]] <- NULL
  X <- as(Matrix::Matrix(as.matrix(dt), sparse = TRUE), "CsparseMatrix")
  rownames(X) <- make.unique(as.character(genes))
  X
}

# .h5 (10x/CellRanger); multiome h5 returns a list -> take Gene Expression.
load_h5 <- function(path) {
  m <- Seurat::Read10X_h5(path)
  if (is.list(m)) m <- m[["Gene Expression"]]
  m
}

# ---- utilities ---------------------------------------------------------------
merge_by_rownames <- function(mat_list) {
  if (length(mat_list) == 1) return(mat_list[[1]])
  all_genes <- Reduce(union, lapply(mat_list, rownames))
  aligned <- lapply(mat_list, function(M) {
    full <- Matrix::Matrix(0, nrow = length(all_genes), ncol = ncol(M), sparse = TRUE)
    rownames(full) <- all_genes; colnames(full) <- colnames(M)
    full[rownames(M), ] <- M
    full
  })
  do.call(cbind, aligned)
}

# Parse a ZT/CT integer out of a label, e.g. "ZT06","CT18","Sample_ZT12" -> 6,18,12.
parse_zt <- function(x) {
  m <- regmatches(x, regexpr("(?i)(ZT|CT)[ _]?[0-9]{1,3}", x, perl = TRUE))
  out <- rep(NA_integer_, length(x))
  hit <- lengths(gregexpr("(?i)(ZT|CT)[ _]?[0-9]{1,3}", x)) > 0 & !is.na(x)
  vals <- suppressWarnings(as.integer(gsub("(?i)[^0-9]", "", m)))
  out[hit] <- vals
  out
}

# Standardize a genes x cells matrix + per-cell ZT into a minimal SCE with the
# columns TimeSCape expects: ZT_str, ZT_hour, CellType, sample.
make_sce <- function(X, zt_hours, cell_type = NULL, sample = NULL) {
  suppressPackageStartupMessages(library(SingleCellExperiment))
  stopifnot(ncol(X) == length(zt_hours))
  cd <- S4Vectors::DataFrame(
    ZT_hour  = as.integer(zt_hours),
    ZT_str   = sprintf("ZT%02d", as.integer(zt_hours)),
    CellType = if (is.null(cell_type)) "all" else cell_type,
    sample   = if (is.null(sample)) NA_character_ else sample
  )
  SingleCellExperiment(assays = list(counts = X), colData = cd)
}
