# ============================================================================
# TimeSCape v0.2 - Pathway Circadian Analysis
#
# Pipeline:
#   1. pull_genesets()      - download GOBP / KEGG gene sets via msigdbr
#   2. .deduplicate_genesets() - remove "POSITIVE_REGULATION_OF_X" when "X" exists
#   3. auc_score_cells()    - AUCell scores (one score per cell per pathway)
#   4. pathway_cosinor()    - cosinor fit on AUCell scores -> pathway-level circadian
#   5. write_pathway_results() - Excel workbook (all + confident sheets)
# ============================================================================


# -- 0. Interactive collection chooser ----------------------------------------

#' Interactively choose an MSigDB collection and subcollection
#'
#' Prints a numbered table of all available collections from msigdbr and
#' prompts the user to pick one.  Returns a list with \code{$collection} and
#' \code{$subcategory} ready to pass directly to \code{pull_genesets()}.
#'
#' In non-interactive sessions (e.g. Rscript batch runs) the function returns
#' the supplied defaults without prompting.
#'
#' @param default_collection  Fallback collection if session is non-interactive.
#' @param default_subcategory Fallback subcategory if session is non-interactive.
#'
#' @return A named list: \code{list(collection = "C2", subcategory = "CP:KEGG_LEGACY")}.
#' @export
choose_collection <- function(default_collection  = "C2",
                               default_subcategory = "CP:KEGG_LEGACY") {
  if (!requireNamespace("msigdbr", quietly = TRUE))
    stop("Install msigdbr first:  install.packages('msigdbr')")

  cols <- tryCatch(
    as.data.frame(msigdbr::msigdbr_collections()),
    error = function(e) stop("Could not fetch msigdbr collections: ", e$message)
  )

  # Build display label: "C2 | CP:KEGG_LEGACY | KEGG Legacy Pathways (186)"
  labels <- mapply(function(cat, sub, name, n) {
    code <- if (nchar(trimws(sub)) > 0)
               paste0(cat, " | ", sub)
             else
               cat
    sprintf("%-22s  %-45s [%d gene sets]", code, name, n)
  },
  cols$gs_collection,
  cols$gs_subcollection,
  cols$gs_collection_name,
  cols$num_genesets,
  SIMPLIFY = TRUE)

  if (!interactive()) {
    message("Non-interactive session - using default: ",
            default_collection, "/", default_subcategory)
    return(list(collection  = default_collection,
                subcategory = default_subcategory))
  }

  cat("\n Available MSigDB collections (msigdbr ", as.character(packageVersion("msigdbr")), "):\n", sep = "")
  cat(rep("-", 80), "\n", sep = "")
  for (i in seq_along(labels)) cat(sprintf(" %2d. %s\n", i, labels[i]))
  cat(rep("-", 80), "\n", sep = "")

  choice <- utils::menu(labels, title = "\nSelect a collection (0 to cancel):")
  if (choice == 0L) stop("No collection selected.")

  selected_cat <- cols$gs_collection[choice]
  selected_sub <- cols$gs_subcollection[choice]

  cat(sprintf("\n  Selected: %s / %s  (%s)\n",
              selected_cat,
              if (nchar(trimws(selected_sub)) > 0) selected_sub else "(no subcategory)",
              cols$gs_collection_name[choice]))

  list(collection  = selected_cat,
       subcategory = selected_sub)
}


# -- 1. Pull and deduplicate gene sets -----------------------------------------

#' Download gene sets from MSigDB via msigdbr, then deduplicate
#'
#' Removes "child" terms whose name is a prefix-extended form of a shorter
#' "parent" term - e.g. "GOBP_POSITIVE_REGULATION_OF_T_CELL_ACTIVATION" is
#' dropped when "GOBP_T_CELL_ACTIVATION" already exists in the set.
#'
#' @param collection  MSigDB collection code. Common choices:
#'   \describe{
#'     \item{"C5"}{Gene Ontology (use with subcategory "GO:BP", "GO:MF", "GO:CC")}
#'     \item{"C2"}{Curated (use with subcategory "CP:KEGG", "CP:REACTOME")}
#'   }
#' @param subcategory Subcategory within the collection.
#'   Examples: \code{"GO:BP"}, \code{"CP:KEGG"}, \code{"CP:REACTOME"}.
#' @param species     Species name as in msigdbr. Default \code{"Mus musculus"}.
#' @param min_size    Minimum gene set size (default 10).
#' @param max_size    Maximum gene set size (default 500).
#' @param deduplicate Logical. Remove positive/negative regulation variants
#'   when the base process exists (default TRUE).
#'
#' @return A named list: each element is a character vector of gene symbols.
#' @export
pull_genesets <- function(
    collection  = "C2",
    subcategory = "CP:KEGG_LEGACY",
    species     = "Mus musculus",
    min_size    = 10L,
    max_size    = 500L,
    deduplicate = FALSE
) {
  if (!requireNamespace("msigdbr", quietly = TRUE))
    stop("Install msigdbr first:  install.packages('msigdbr')")

  # MSigDB renamed CP:KEGG -> CP:KEGG_LEGACY in recent releases (v2023+).
  # Try the requested subcategory first; if it fails with "Unknown subcollection",
  # automatically try the known aliases before giving up.
  kegg_aliases <- list(
    "CP:KEGG"        = c("CP:KEGG_LEGACY", "CP:KEGG_MEDICUS"),
    "CP:KEGG_LEGACY" = c("CP:KEGG"),
    "KEGG"           = c("CP:KEGG_LEGACY", "CP:KEGG")
  )

  try_subcats <- c(subcategory, kegg_aliases[[subcategory]])
  try_subcats <- unique(try_subcats[!is.na(try_subcats)])

  db <- NULL
  for (sc in try_subcats) {
    message("Downloading MSigDB gene sets: ", collection, "/", sc,
            " for ", species, " ...")
    db <- tryCatch(
      msigdbr::msigdbr(species     = species,
                       category    = collection,
                       subcategory = sc),
      error = function(e) {
        if (grepl("Unknown subcollection|Unknown sub", e$message, ignore.case = TRUE)) {
          message("  '", sc, "' not found in this msigdbr version - trying next alias...")
          NULL
        } else {
          stop(e)
        }
      }
    )
    if (!is.null(db)) { subcategory <- sc; break }
  }

  if (is.null(db)) {
    avail <- tryCatch(
      paste(unique(msigdbr::msigdbr_collections()$gs_subcat), collapse = ", "),
      error = function(e) "(run msigdbr::msigdbr_collections() to check)"
    )
    stop(sprintf(
      "Could not download '%s/%s'. Available subcategories:\n  %s",
      collection, subcategory, avail))
  }

  # Build named list: pathway_name -> unique gene symbols
  gs_list <- split(db$gene_symbol, db$gs_name)
  gs_list <- lapply(gs_list, unique)

  # Size filter
  sz      <- lengths(gs_list)
  gs_list <- gs_list[sz >= min_size & sz <= max_size]
  message(sprintf("  %d gene sets after size filter [%d-%d genes]",
                  length(gs_list), min_size, max_size))

  # Deduplication
  if (deduplicate) {
    gs_list <- .deduplicate_genesets(gs_list)
    message(sprintf("  %d gene sets after deduplication", length(gs_list)))
  }

  gs_list
}


#' Remove redundant positive/negative/regulation variants from a gene-set list
#'
#' Case-insensitive removal of five modifier prefixes when the base process
#' already exists in the list:
#'   POSITIVE_REGULATION_OF_X  -> base X
#'   NEGATIVE_REGULATION_OF_X  -> base X
#'   REGULATION_OF_X           -> base X
#'   POSITIVE_X                -> base X
#'   NEGATIVE_X                -> base X
#'
#' Only removes a variant if the exact base name (same prefix, same suffix,
#' same case as stored) is present after size filtering.
#'
#' @param gs_list  Named list of gene-set character vectors.
#' @param verbose  Print a table of removed sets (default FALSE).
#' @return Deduplicated named list.
#' @keywords internal
.deduplicate_genesets <- function(gs_list, verbose = FALSE) {
  nms    <- names(gs_list)
  nms_up <- toupper(nms)           # upper-case copy for case-insensitive matching

  remove   <- logical(length(nms))
  base_of  <- character(length(nms))   # records which base each variant maps to
  reason   <- character(length(nms))

  # Five modifier patterns, checked in order of specificity (longest first)
  modifiers <- c(
    "POSITIVE_REGULATION_OF_",
    "NEGATIVE_REGULATION_OF_",
    "REGULATION_OF_",
    "POSITIVE_",
    "NEGATIVE_"
  )

  # Build a regex that matches any of the five modifiers (case-insensitive via toupper)
  mod_alt <- paste(modifiers, collapse = "|")
  rgx     <- paste0("^(.+?)_(", mod_alt, ")(.+)$")

  m <- regmatches(nms_up, regexec(rgx, nms_up, perl = TRUE))

  for (i in seq_along(nms)) {
    parts <- m[[i]]
    if (length(parts) < 4) next          # no modifier match - keep as-is

    prefix_up  <- parts[2]               # e.g. "GOBP"
    mod_up     <- parts[3]               # e.g. "POSITIVE_REGULATION_OF_"
    suffix_up  <- parts[4]               # e.g. "T_CELL_ACTIVATION"
    base_up    <- paste0(prefix_up, "_", suffix_up)

    # Find the actual (original-case) base in the list
    hit <- which(nms_up == base_up)
    if (length(hit) > 0) {
      remove[i]  <- TRUE
      base_of[i] <- nms[hit[1]]
      reason[i]  <- gsub("_$", "", mod_up)   # tidy label for the table
    }
  }

  n_removed <- sum(remove)
  message(sprintf("  Removed %d modifier-variant sets (base process present)",
                  n_removed))

  if (verbose && n_removed > 0) {
    tbl <- data.frame(
      removed  = nms[remove],
      base     = base_of[remove],
      modifier = reason[remove],
      stringsAsFactors = FALSE
    )
    print(tbl, row.names = FALSE)
  }

  gs_list[!remove]
}


#' Inspect gene-set list: show names, sizes, and deduplication status
#'
#' Useful for debugging.  Returns (and optionally writes) a data.frame with
#' every gene set name, its size, and whether it would be removed by
#' \code{.deduplicate_genesets()}.
#'
#' @param gs_list   Named list of gene-set vectors (before or after dedup).
#' @param outfile   Optional CSV path to write the table. NULL = no file.
#' @return A data.frame with columns: name, size, modifier, base, would_remove.
#' @export
inspect_genesets <- function(gs_list, outfile = NULL) {
  nms    <- names(gs_list)
  nms_up <- toupper(nms)

  modifiers <- c(
    "POSITIVE_REGULATION_OF_",
    "NEGATIVE_REGULATION_OF_",
    "REGULATION_OF_",
    "POSITIVE_",
    "NEGATIVE_"
  )
  mod_alt <- paste(modifiers, collapse = "|")
  rgx     <- paste0("^(.+?)_(", mod_alt, ")(.+)$")
  m       <- regmatches(nms_up, regexec(rgx, nms_up, perl = TRUE))

  modifier_col    <- character(length(nms))
  base_col        <- character(length(nms))
  would_remove    <- logical(length(nms))

  for (i in seq_along(nms)) {
    parts <- m[[i]]
    if (length(parts) < 4) next
    prefix_up <- parts[2]; mod_up <- parts[3]; suffix_up <- parts[4]
    base_up   <- paste0(prefix_up, "_", suffix_up)
    hit       <- which(nms_up == base_up)
    modifier_col[i] <- gsub("_$", "", mod_up)
    if (length(hit) > 0) {
      base_col[i]     <- nms[hit[1]]
      would_remove[i] <- TRUE
    }
  }

  tbl <- data.frame(
    name         = nms,
    size         = lengths(gs_list),
    modifier     = modifier_col,
    base         = base_col,
    would_remove = would_remove,
    stringsAsFactors = FALSE
  )

  cat(sprintf("Total sets     : %d\n", nrow(tbl)))
  cat(sprintf("Would remove   : %d\n", sum(tbl$would_remove)))
  cat(sprintf("Would keep     : %d\n", sum(!tbl$would_remove)))
  cat(sprintf("Modifier types removed:\n"))
  print(table(tbl$modifier[tbl$would_remove]))

  if (!is.null(outfile)) {
    write.csv(tbl, outfile, row.names = FALSE)
    message("Written -> ", outfile)
  }

  invisible(tbl)
}



# -- 2. Phase-bin enrichment ---------------------------------------------------

#' Phase-bin enrichment: group circadian genes by acrophase, enrich each bin,
#' and build phase-restricted gene sets for AUCell
#'
#' Genes in the same pathway but opposite acrophases cancel each other when
#' scored together - a ZT6-peaking gene and a ZT18-peaking gene in the same
#' AUCell set produce a flat average with no circadian signal.
#' This function solves that by:
#'   1. Binning confident circadian genes into narrow acrophase windows.
#'   2. Running clusterProfiler::enricher() ORA per bin using the same
#'      TERM2GENE data.frame built from msigdbr for the rest of the pipeline.
#'      The background is the set of genes actually tested by run_timescape()
#'      - not the whole genome.
#'   3. Building PHASE-RESTRICTED gene sets = pathway genes  intersect  bin genes.
#'      Every member peaks in the same narrow window so AUCell scores
#'      oscillate coherently.
#'
#' @param T1            Stats data.frame returned by \code{run_timescape()}$T1.
#' @param conf_mask     Logical vector (length = nrow(T1)) marking confident genes.
#' @param genesets      Named list of gene-symbol vectors (e.g. from
#'   \code{pull_genesets()}); each element holds one pathway's genes.
#' @param bin_width     Phase window width in hours (default 1). Use 3 for
#'   8-ZT designs (one ZT interval per bin); use 1 for tight co-regulation.
#' @param n_top         Max enriched pathways kept per bin (default 5).
#' @param min_bin_genes Minimum confident genes in a bin to attempt ORA (default 5).
#' @param p_thresh      P-value threshold for ORA hits (default 0.05).
#' @param use_padj      Logical. If TRUE filter on BH-adjusted p (p.adjust);
#'   if FALSE (default) filter on raw p-value.  Raw is recommended for small
#'   bins where BH over-corrects.
#' @param min_overlap   Minimum overlapping genes for a pathway hit (default 3).
#' @param exclude_patterns Optional character vector of regex patterns.
#'   Pathways whose IDs match any pattern are dropped before keeping top hits.
#'   e.g. \code{c("SARS", "CARDIAC", "PARKINSON", "AXON_GUID")}.
#'
#' @return Invisibly: a list with
#'   \describe{
#'     \item{$bin_table}{data.frame of confident genes with a \code{phase_bin} column.}
#'     \item{$ora_results}{Named list (one entry per active bin) of enricher
#'       result data.frames sorted by p-value.  Columns: Pathway, Overlap,
#'       Pathway_size, Bin_genes, Overlap_genes, pvalue, pvalue_adj.}
#'     \item{$phase_gs}{Named list of phase-restricted gene sets ready for
#'       \code{auc_score_cells()}.  Names: "ZT<a>-<b>__<PATHWAY>".}
#'   }
#' @export
phase_bin_analysis <- function(
    T1,
    conf_mask,
    genesets,
    bin_width       = 2,       # Recommendation: 2hr bins are often more robust than 1hr
    n_top           = 5L,
    min_overlap     = 3L,
    min_bin_genes   = 5L,
    p_thresh        = 0.05,
    use_padj        = TRUE,    # Better to use TRUE with clusterProfiler for rigour
    exclude_patterns = c("DISEASE", "VIRAL", "INFECTION") # NOTE: "CANCER" removed from
                                                           # default - cancer pathways are
                                                           # often relevant in tumour datasets.
                                                           # Add it back explicitly if needed.
) {
  if (!requireNamespace("clusterProfiler", quietly = TRUE))
    stop("clusterProfiler is required. Install with: BiocManager::install('clusterProfiler')")
  
  T1_conf   <- T1[conf_mask, , drop = FALSE]
  all_genes <- T1$Genes          
  
  # Format genesets for clusterProfiler
  term2gene <- data.frame(
    term = rep(names(genesets), lengths(genesets)),
    gene = unlist(genesets)
  )
  
  # 1. Bins (Fixed for 24h cycle)
  breaks     <- seq(0, 24, by = bin_width)
  bin_labels <- sprintf("ZT%02.0f-%02.0f", head(breaks, -1), tail(breaks, -1))
  T1_conf$phase_bin <- cut(T1_conf$Acrophase_24, breaks=breaks, labels=bin_labels, 
                           include.lowest=TRUE, right=FALSE)
  
  ora_results <- list()
  phase_gs    <- list()
  active_bins <- names(table(T1_conf$phase_bin))[table(T1_conf$phase_bin) >= min_bin_genes]
  
  for (bin in active_bins) {
    bin_genes <- T1_conf$Genes[as.character(T1_conf$phase_bin) == bin]
    
    # 2. clusterProfiler ORA
    res <- clusterProfiler::enricher(
      gene = bin_genes, universe = all_genes, TERM2GENE = term2gene,
      pvalueCutoff = 1, qvalueCutoff = 1
    )
    
    if (is.null(res) || nrow(res@result) == 0) next
    
    df <- res@result
    
    # 3. Calculate "Rich Factor" (Overlap / Pathway Size)
    # This tells you how 'concentrated' the pathway is in this ZT bin
    path_sizes <- sapply(df$ID, function(x) length(genesets[[x]]))
    # Guard against division by zero (pathway name not found in genesets -> length 0)
    df$RichFactor <- ifelse(path_sizes > 0, df$Count / path_sizes, NA_real_)
    
    # 4. Filter
    if (!is.null(exclude_patterns)) {
      excl_rgx <- paste(exclude_patterns, collapse = "|")
      df <- df[!grepl(excl_rgx, df$ID, ignore.case = TRUE), ]
    }
    
    filter_col <- if (use_padj) df$p.adjust else df$pvalue
    sig_df     <- df[filter_col < p_thresh & df$Count >= min_overlap, ]
    
    if (nrow(sig_df) > 0) {
      sig_df <- sig_df[order(sig_df$pvalue), ]
      top_df <- head(sig_df, n_top)
      
      # Clean up table for output
      top_df <- data.frame(
        Bin           = bin,
        Pathway       = top_df$ID,
        pvalue        = top_df$pvalue,
        p_adj         = top_df$p.adjust,
        Overlap       = top_df$Count,
        RichFactor    = round(top_df$RichFactor, 3),
        Genes         = gsub("/", ";", top_df$geneID)
      )
      
      ora_results[[bin]] <- top_df
      
      # Build Phase Sets
      for (i in seq_len(nrow(top_df))) {
        ov_g <- strsplit(top_df$Genes[i], ";")[[1]]
        if (length(ov_g) >= 2) {
          gs_name <- paste0(bin, "__", top_df$Pathway[i])
          phase_gs[[gs_name]] <- ov_g
        }
      }
    }
  }
  
  return(list(bin_table = T1_conf, ora_results = ora_results, phase_gs = phase_gs))
}



# -- 3. AUCell scoring ----------------------------------------------------------

#' Score cells for pathway activity using AUCell
#'
#' Builds a ranking of genes per cell from the expression matrix, then
#' computes the Area Under the Curve (AUC) for each gene set.  Returns a
#' matrix of AUC scores (pathways x cells).
#'
#' @param obj         Seurat or SingleCellExperiment object.
#' @param genesets    Named list of gene-symbol vectors (from \code{pull_genesets()}).
#' @param use_norm    Logical. Use normalised slot (TRUE, default) or raw counts.
#' @param auc_max_rank Fraction of genes to use for AUC calculation (default 0.05 = top 5\%).
#' @param n_cores     Number of cores for AUCell (default 1).
#' @param min_gs_size  Minimum gene-set size kept after overlapping with the matrix (default 3).
#'
#' @return A pathways x cells matrix of AUC scores (values 0-1).
#' @export
auc_score_cells <- function(
    obj,
    genesets,
    use_norm     = TRUE,
    auc_max_rank = 0.05,
    n_cores      = 1L,
    min_gs_size  = 3L    # lower than default 5 to support phase-restricted sets
) {
  for (pkg in c("AUCell", "BiocParallel")) {
    if (!requireNamespace(pkg, quietly = TRUE))
      stop("Install ", pkg, " first:\n",
           "BiocManager::install(c('AUCell', 'BiocParallel'))")
  }

  message("Building per-cell gene rankings for AUCell ...")
  expr_mat <- .get_matrix(obj, use_normalized = use_norm)
  ngenes   <- nrow(expr_mat)

  # Convert AUC max rank from fraction to absolute gene count
  auc_rank <- max(1L, as.integer(round(auc_max_rank * ngenes)))
  message(sprintf("  Matrix: %d genes x %d cells | AUC top-%d genes (%.1f%%)",
                  ngenes, ncol(expr_mat), auc_rank, auc_max_rank * 100))

  # Only keep gene sets whose genes overlap with the expression matrix
  gs_filt  <- lapply(genesets, intersect, rownames(expr_mat))
  sz       <- lengths(gs_filt)
  gs_filt  <- gs_filt[sz >= min_gs_size]
  message(sprintf("  %d / %d gene sets have >=%d genes in the expression matrix",
                  length(gs_filt), length(genesets), min_gs_size))
  if (length(gs_filt) == 0)
    stop("No gene sets overlap the expression matrix. Check species / gene symbols.")

  # Build rankings (cells ranked by expression, one column per cell).
  # nCores / BPPARAM were removed from both AUCell functions in recent versions;
  # passing either causes an error.  Run single-threaded (AUCell is fast enough
  # for most datasets at n_cores = 1 via its own internal chunking).
  rankings <- AUCell::AUCell_buildRankings(
    expr_mat,
    plotStats = FALSE
  )

  # Score gene sets in chunks so progress is visible.
  # AUCell_calcAUC no longer exposes a progress bar in recent versions,
  # so we split gs_filt into chunks and report after each one.
  n_sets     <- length(gs_filt)
  chunk_size <- 1L   # 1 = progress per pathway; increase (e.g. 10) for fewer updates
  chunks     <- split(seq_len(n_sets),
                      ceiling(seq_len(n_sets) / chunk_size))
  n_chunks   <- length(chunks)

  cat(sprintf("Computing AUC scores (%d pathways)...\n", n_sets))

  auc_rows <- vector("list", n_chunks)
  for (i in seq_along(chunks)) {
    idx      <- chunks[[i]]
    done     <- idx[length(idx)]
    pct      <- round(100 * done / n_sets)
    cat(sprintf("\r  [%-20s] %3d%%  (%d / %d pathways)",
                strrep("=", round(20 * done / n_sets)), pct, done, n_sets))
    flush.console()

    auc_chunk   <- AUCell::AUCell_calcAUC(
      gs_filt[idx],
      rankings,
      aucMaxRank = auc_rank,
      verbose    = FALSE
    )
    auc_rows[[i]] <- AUCell::getAUC(auc_chunk)
  }
  cat(sprintf("\r  [%s] 100%%  (%d / %d pathways) - done.\n",
              strrep("=", 20), n_sets, n_sets))

  # Return as plain numeric matrix: pathways x cells
  do.call(rbind, auc_rows)
}


# -- 3. Pathway-level cosinor --------------------------------------------------

#' Run cosinor on AUCell pathway scores for one cell type
#'
#' Treats each pathway's AUC score as if it were a "gene" and fits the same
#' cosinor model used by \code{estimate_phaseR}.  Returns a results table
#' comparable to \code{run_timescape}'s T1, plus per-ZT mean scores for heatmap.
#'
#' @param auc_mat      Pathways x cells matrix from \code{auc_score_cells()}.
#' @param meta         data.frame of cell-level metadata (.get_meta(obj)).
#' @param celltype_col Metadata column name for cell type.
#' @param zt_col       Metadata column name for ZT strings.
#' @param tmeta        data.frame from \code{build_tmeta()}.
#' @param target_ct    Character. Cell type to analyse (must match celltype_col values).
#' @param period12     Logical. 12-hr (TRUE) or 24-hr (FALSE, default).
#' @param custom_zt    Optional character vector to restrict ZT time points.
#'
#' @return A list with:
#'   \describe{
#'     \item{stats}{data.frame - one row per pathway; same columns as run_timescape T1.}
#'     \item{zt_means}{data.frame - per-ZT mean AUC; pathways x ZT.}
#'   }
#' @export
pathway_cosinor <- function(
    auc_mat,
    meta,
    celltype_col,
    zt_col,
    tmeta,
    target_ct,
    period12  = FALSE,
    custom_zt = NULL
) {
  # Cell mask
  ct_mask  <- as.character(meta[[celltype_col]]) == target_ct
  zt_strs  <- as.character(meta[[zt_col]])[ct_mask]
  if (!is.null(custom_zt)) {
    keep    <- zt_strs %in% custom_zt
    ct_mask[ct_mask][!keep] <- FALSE
    zt_strs <- zt_strs[keep]
  }

  n_cells <- sum(ct_mask)
  if (n_cells < 10L)
    stop(sprintf("Only %d cells for '%s' - too few for pathway cosinor.", n_cells, target_ct))

  # Subset AUC matrix to this cell type
  auc_ct   <- auc_mat[, ct_mask, drop = FALSE]
  zt_num   <- tmeta$ZT_times[match(zt_strs, tmeta$zt_str)]
  zt_present <- sort(unique(zt_num[!is.na(zt_num)]))
  nzts       <- length(zt_present)

  if (nzts < 4L)
    stop(sprintf("Only %d ZT time points for '%s' - need >=4.", nzts, target_ct))

  zt_labels  <- tmeta$zt_str[match(zt_present, tmeta$ZT_times)]
  npaths     <- nrow(auc_ct)
  path_names <- rownames(auc_ct)
  message(sprintf("Pathway cosinor: %d pathways x %d cells (%d ZT points) for '%s'",
                  npaths, n_cells, nzts, target_ct))

  period <- if (period12) 12 else 24

  # Fit cosinor for each pathway
  res <- lapply(seq_len(npaths), function(i) {
    Xg_zts <- lapply(zt_present, function(z) {
      idx <- which(zt_num == z)
      if (length(idx) == 0L) return(numeric(0))
      as.numeric(auc_ct[i, idx])
    })
    estimate_phaseR(Xg_zts, zt_present, period12, "Ftest")
  })

  amp_v   <- vapply(res, `[[`, numeric(1), "amp")
  mesor_v <- vapply(res, `[[`, numeric(1), "mesor")
  acro_v  <- vapply(res, `[[`, numeric(1), "acrophase")
  pval_v  <- vapply(res, `[[`, numeric(1), "p_value")
  rho_v   <- vapply(res, `[[`, numeric(1), "rho")
  pmac_v  <- vapply(res, `[[`, numeric(1), "p_value_macro")

  acro24  <- acro_v %% 24
  padj_v  <- stats::p.adjust(pval_v,  method = "BH")
  padj_mac<- stats::p.adjust(pmac_v,  method = "BH")

  # Per-ZT mean AUC
  R0_mat <- matrix(NA_real_, nrow = npaths, ncol = nzts)
  for (j in seq_along(zt_present)) {
    idx <- which(zt_num == zt_present[j])
    if (length(idx) > 0L)
      R0_mat[, j] <- rowMeans(auc_ct[, idx, drop = FALSE], na.rm = TRUE)
  }

  stats_df <- data.frame(
    Pathway         = path_names,
    Amp             = amp_v,
    Abs_Amp         = abs(amp_v),
    Mesor           = mesor_v,
    Acrophase       = acro_v,
    Acrophase_24    = acro24,
    Period          = rep(period, npaths),
    pvalue          = pval_v,
    pvalue_adj      = padj_v,
    Sine_corr       = rho_v,
    pvalue_corr     = pmac_v,
    pvalue_adj_corr = padj_mac,
    stringsAsFactors = FALSE
  )

  # Remove failed fits
  valid     <- !is.na(stats_df$pvalue) & !is.na(stats_df$pvalue_corr)
  stats_df  <- stats_df[valid, ]
  R0_mat    <- R0_mat[valid, , drop = FALSE]

  # Sort by adjusted correlation p-value
  ord       <- order(stats_df$pvalue_adj_corr, stats_df$pvalue_adj,
                     stats_df$Acrophase_24, -stats_df$Abs_Amp)
  stats_df  <- stats_df[ord, ]
  R0_mat    <- R0_mat[ord, , drop = FALSE]
  rownames(stats_df) <- NULL

  zt_df     <- data.frame(Pathway = stats_df$Pathway, stringsAsFactors = FALSE)
  for (j in seq_along(zt_labels)) zt_df[[zt_labels[j]]] <- R0_mat[, j]

  n_conf <- sum(stats_df$pvalue < 0.05 & stats_df$pvalue_corr < 0.05)
  message(sprintf("  Pathways tested: %d | Confident (p<0.05 both): %d",
                  nrow(stats_df), n_conf))

  list(stats = stats_df, zt_means = zt_df)
}


# -- 4. Write pathway results to Excel -----------------------------------------

#' Write pathway cosinor results to a formatted Excel workbook
#'
#' Creates a two-sheet workbook: "All_Pathways" (all tested) and
#' "Confident_Pathways" (p<0.05 for both F-test and Pearson correlation).
#' Columns are auto-width; confident rows are highlighted in the All sheet.
#'
#' @param results   List returned by \code{pathway_cosinor()} - must have \code{$stats}.
#' @param outpath   Full path for the output .xlsx file.
#' @param celltype  Cell type label used in the sheet title (default "").
#'
#' @return Invisibly: the \code{outpath}.
#' @export
write_pathway_results <- function(results, outpath, celltype = "") {
  for (pkg in c("openxlsx")) {
    if (!requireNamespace(pkg, quietly = TRUE))
      stop("Install openxlsx first:  install.packages('openxlsx')")
  }

  stats_df <- results$stats
  conf_mask <- stats_df$pvalue < 0.05 & stats_df$pvalue_corr < 0.05
  conf_df   <- stats_df[conf_mask, ]

  wb <- openxlsx::createWorkbook()

  # -- Sheet 1: All pathways --------------------------------------------------
  openxlsx::addWorksheet(wb, "All_Pathways")
  openxlsx::writeData(wb, "All_Pathways", stats_df, rowNames = FALSE)
  openxlsx::setColWidths(wb, "All_Pathways", cols = seq_len(ncol(stats_df)),
                         widths = "auto")

  # Highlight confident rows in yellow
  conf_rows <- which(conf_mask) + 1L  # +1 for header
  if (length(conf_rows) > 0L) {
    hi_style <- openxlsx::createStyle(fgFill = "#FFF2CC")
    openxlsx::addStyle(wb, "All_Pathways", style = hi_style,
                       rows = conf_rows, cols = seq_len(ncol(stats_df)),
                       gridExpand = TRUE, stack = TRUE)
  }

  # Header style
  hdr_style <- openxlsx::createStyle(
    fontColour = "#FFFFFF", fgFill = "#2F4F8F",
    halign = "center", textDecoration = "bold"
  )
  openxlsx::addStyle(wb, "All_Pathways", style = hdr_style,
                     rows = 1L, cols = seq_len(ncol(stats_df)),
                     gridExpand = TRUE, stack = TRUE)

  # -- Sheet 2: Confident pathways ----------------------------------------------
  openxlsx::addWorksheet(wb, "Confident_Pathways")
  openxlsx::writeData(wb, "Confident_Pathways", conf_df, rowNames = FALSE)
  openxlsx::setColWidths(wb, "Confident_Pathways", cols = seq_len(ncol(conf_df)),
                         widths = "auto")
  openxlsx::addStyle(wb, "Confident_Pathways", style = hdr_style,
                     rows = 1L, cols = seq_len(ncol(conf_df)),
                     gridExpand = TRUE, stack = TRUE)

  openxlsx::saveWorkbook(wb, outpath, overwrite = TRUE)
  message("Pathway results saved -> ", outpath)
  invisible(outpath)
}


# -- 7. Pathway circadian plot (violin / dots + cosine fit) --------------------

#' Plot a single pathway's AUC scores across ZT time points with cosine fit
#'
#' Mirrors \code{plot_gene_single()} but for pathway-level AUCell scores.
#' Shows per-cell AUC values (jittered dots or violin) per ZT time point,
#' per-ZT mean as orange points, and the fitted cosine curve in blue.
#'
#' @param auc_mat       Pathways x cells matrix from \code{auc_score_cells()}.
#' @param path_results  List returned by \code{pathway_cosinor()} with \code{$stats} and \code{$zt_means}.
#' @param meta          data.frame of cell-level metadata (\code{.get_meta(obj)}).
#' @param celltype_col  Metadata column for cell type.
#' @param zt_col        Metadata column for ZT strings.
#' @param tmeta         data.frame from \code{build_tmeta()}.
#' @param target_ct     Cell type name (must match celltype_col values).
#' @param target_pathway Exact pathway name (rowname in \code{auc_mat}).
#' @param period12      Logical. 12-hr (TRUE) or 24-hr (FALSE, default).
#' @param use_violin    Logical. Violin density (TRUE) or jittered dots (FALSE, default).
#' @param custom_zt     Optional character vector to filter ZT time points.
#'
#' @return A ggplot2 object.
#' @export
plot_pathway_single <- function(
    auc_mat,
    path_results,
    meta,
    celltype_col,
    zt_col,
    tmeta,
    target_ct,
    target_pathway,
    period12    = FALSE,
    use_violin  = FALSE,
    custom_zt   = NULL
) {
  # -- Find pathway in results -------------------------------------------------
  stats_df <- path_results$stats
  pi_row   <- which(stats_df$Pathway == target_pathway)
  if (length(pi_row) == 0)
    stop(sprintf("Pathway '%s' not found in path_results$stats.", target_pathway))
  pi_row <- pi_row[1]

  amp_g   <- stats_df$Amp[pi_row]
  acro_g  <- stats_df$Acrophase[pi_row]
  mesor_g <- stats_df$Mesor[pi_row]
  acro_24 <- stats_df$Acrophase_24[pi_row]
  pval    <- stats_df$pvalue[pi_row]
  pcorr   <- stats_df$pvalue_corr[pi_row]
  period_val <- if (period12) 12 else 24

  # -- Subset cells ------------------------------------------------------------
  ct_mask  <- as.character(meta[[celltype_col]]) == target_ct
  zt_strs  <- as.character(meta[[zt_col]])[ct_mask]
  if (!is.null(custom_zt)) {
    keep    <- zt_strs %in% custom_zt
    ct_mask[ct_mask][!keep] <- FALSE
    zt_strs <- zt_strs[keep]
  }
  zt_num   <- tmeta$ZT_times[match(zt_strs, tmeta$zt_str)]
  zt_present <- sort(unique(zt_num[!is.na(zt_num)]))
  n_cells  <- sum(ct_mask)

  # -- AUC scores for this pathway ---------------------------------------------
  pi_mat   <- which(rownames(auc_mat) == target_pathway)
  if (length(pi_mat) == 0)
    stop(sprintf("Pathway '%s' not found in auc_mat rownames.", target_pathway))
  auc_vals <- as.numeric(auc_mat[pi_mat[1], ct_mask])

  sc_data  <- data.frame(ZT = zt_num, AUC = auc_vals)
  sc_data  <- sc_data[!is.na(sc_data$ZT), ]

  # -- Per-ZT means from path_results$zt_means ---------------------------------
  zt_df    <- path_results$zt_means
  pm_row   <- which(zt_df$Pathway == target_pathway)
  zt_cols  <- setdiff(colnames(zt_df), "Pathway")
  zt_numeric_m <- tmeta$ZT_times[match(zt_cols, tmeta$zt_str)]
  if (length(pm_row) > 0) {
    Rzts <- as.numeric(zt_df[pm_row[1], zt_cols])
  } else {
    Rzts <- tapply(sc_data$AUC, sc_data$ZT, mean, na.rm = TRUE)[as.character(zt_numeric_m)]
  }

  # -- Cosine curve -------------------------------------------------------------
  t0   <- min(zt_present); tf <- max(zt_present)
  tval <- seq(t0, tf, length.out = 300)
  fval <- amp_g * cos(2*pi*(tval - acro_g) / period_val) + mesor_g

  cos_df  <- data.frame(ZT = tval, AUC = fval)
  mean_df <- data.frame(ZT = zt_numeric_m, AUC = Rzts)

  # -- Colours (matches gene plot style) ---------------------------------------
  col_cos  <- "#2278B5"; col_mean <- "#D65A0C"
  col_dots <- "#4D7FD1"; col_acro <- "#7A0000"; col_viol <- "#99CCEE"

  # -- Theme --------------------------------------------------------------------
  wt <- ggplot2::theme_bw() +
    ggplot2::theme(
      panel.background  = ggplot2::element_rect(fill="white", colour=NA),
      plot.background   = ggplot2::element_rect(fill="white", colour=NA),
      panel.grid.major  = ggplot2::element_line(colour="#d4d4d4"),
      panel.grid.minor  = ggplot2::element_blank(),
      axis.text         = ggplot2::element_text(colour="black", size=11),
      axis.title        = ggplot2::element_text(colour="black", size=11),
      plot.title        = ggplot2::element_text(colour="black", size=9, face="bold"),
      legend.background = ggplot2::element_rect(fill="white", colour="#b0b0b0"),
      legend.text       = ggplot2::element_text(colour="black", size=10),
      legend.title      = ggplot2::element_blank(),
      legend.position   = "top", legend.direction = "horizontal"
    )

  # Pretty pathway label: replace underscores, drop GOBP_ prefix
  path_label <- gsub("^GOBP_|^KEGG_|^REACTOME_|^HALLMARK_", "", target_pathway)
  path_label <- gsub("_", " ", path_label)
  path_label <- tools::toTitleCase(tolower(path_label))

  p <- ggplot2::ggplot() + wt +
    ggplot2::scale_x_continuous(breaks = zt_present) +
    ggplot2::labs(
      x     = "Zeitgeber Time (hrs)",
      y     = "AUCell score",
      title = sprintf("%s\nF-test p=%.3g | Corr p=%.3g | Phase ZT%.1f | N=%d",
                      path_label, pval, pcorr, acro_24, n_cells)
    )

  if (use_violin && nrow(sc_data) > 0) {
    sc_data$ZT_f <- factor(sc_data$ZT)
    y_max <- max(stats::quantile(sc_data$AUC, 0.99, na.rm=TRUE) * 1.15,
                 max(Rzts, na.rm=TRUE) * 3, na.rm=TRUE)
    p <- p +
      ggplot2::geom_violin(
        data = sc_data,
        ggplot2::aes(x=ZT, y=AUC, group=ZT_f, fill="Violin"),
        colour=col_cos, alpha=0.50, linewidth=0.4
      ) +
      ggplot2::scale_fill_manual(values=c("Violin"=col_viol))
  } else if (nrow(sc_data) > 0) {
    set.seed(42)
    p <- p +
      ggplot2::geom_jitter(
        data=sc_data,
        ggplot2::aes(x=ZT, y=AUC, colour="Cells"),
        width=0.35, alpha=0.3, size=0.8, inherit.aes=FALSE
      ) +
      ggplot2::scale_colour_manual(
        values=c("Cells"=col_dots, "Cosine fit"=col_cos, "Mean per ZT"=col_mean),
        breaks=c("Cosine fit","Mean per ZT")
      )
  }

  p <- p +
    ggplot2::geom_line(data=cos_df,
                       ggplot2::aes(x=ZT, y=AUC, colour="Cosine fit"),
                       linewidth=2.2, inherit.aes=FALSE) +
    ggplot2::geom_line(data=mean_df,
                       ggplot2::aes(x=ZT, y=AUC, colour="Mean per ZT"),
                       linewidth=1.8, inherit.aes=FALSE) +
    ggplot2::geom_point(data=mean_df,
                        ggplot2::aes(x=ZT, y=AUC, colour="Mean per ZT"),
                        size=3.5, inherit.aes=FALSE) +
    ggplot2::geom_vline(xintercept=acro_24, linetype="dashed",
                        colour=col_acro, linewidth=1.0) +
    ggplot2::annotate("text", x=acro_24, y=-Inf,
                      label=sprintf("ZT%.1f", acro_24),
                      vjust=-0.4, hjust=-0.1, colour=col_acro, size=3.5)

  if (!use_violin) {
    p <- p +
      ggplot2::scale_colour_manual(
        values = c("Cells"=col_dots, "Cosine fit"=col_cos, "Mean per ZT"=col_mean),
        breaks = c("Cosine fit","Mean per ZT")
      )
  } else {
    p <- p +
      ggplot2::scale_colour_manual(
        values = c("Cosine fit"=col_cos, "Mean per ZT"=col_mean),
        breaks = c("Cosine fit","Mean per ZT")
      )
  }

  p
}


#' Batch-save pathway circadian plots for top N confident pathways
#'
#' @param auc_mat      Pathways x cells matrix from \code{auc_score_cells()}.
#' @param path_results List from \code{pathway_cosinor()}.
#' @param meta         data.frame of cell-level metadata.
#' @param celltype_col Metadata column for cell type.
#' @param zt_col       Metadata column for ZT strings.
#' @param tmeta        data.frame from \code{build_tmeta()}.
#' @param target_ct    Cell type name.
#' @param n_top        Number of top confident pathways to plot (default 20).
#' @param period12     Logical. 12-hr (TRUE) or 24-hr (FALSE, default).
#' @param use_violin   Logical. Violin (TRUE) or jittered dots (FALSE, default).
#' @param outdir       Directory to save PNGs.
#' @param custom_zt    Optional character vector to filter ZT time points.
#'
#' @return Invisibly: character vector of saved file paths.
#' @export
save_batch_pathway_plots <- function(
    auc_mat,
    path_results,
    meta,
    celltype_col,
    zt_col,
    tmeta,
    target_ct,
    n_top      = 20L,
    period12   = FALSE,
    use_violin = FALSE,
    outdir,
    custom_zt  = NULL
) {
  stats_df <- path_results$stats
  conf_mask <- stats_df$pvalue < 0.05 & stats_df$pvalue_corr < 0.05
  conf_df   <- stats_df[conf_mask, ]

  if (nrow(conf_df) == 0) {
    message("No confident pathways to plot.")
    return(invisible(character(0)))
  }

  top_paths <- head(conf_df$Pathway, n_top)
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  ct_safe   <- gsub("^_|_$", "", gsub("_+", "_", gsub("[^[:alnum:]_]", "_", trimws(target_ct))))
  saved     <- character(length(top_paths))

  for (i in seq_along(top_paths)) {
    pw  <- top_paths[i]
    # Trim to 60 chars for filename only - plot title keeps the full name
    pw_safe <- substr(gsub("[^[:alnum:]_]", "_", pw), 1, 60)
    out_png <- file.path(outdir, sprintf("%s_%02d_%s.png", ct_safe, i, pw_safe))

    p <- tryCatch(
      plot_pathway_single(
        auc_mat, path_results, meta, celltype_col, zt_col, tmeta,
        target_ct, pw, period12, use_violin, custom_zt
      ),
      error = function(e) { message("  Skip ", pw, ": ", e$message); NULL }
    )
    if (!is.null(p)) {
      ggplot2::ggsave(out_png, plot=p, width=8, height=5, dpi=150, bg="white")
      saved[i] <- out_png
    }
  }

  message(sprintf("Saved %d pathway plots -> %s", sum(nzchar(saved)), outdir))
  invisible(saved[nzchar(saved)])
}
