# =============================================================================
# 10_phase_plots.R  —  violin + fitted-cosine panels (acrophase visualization)
# =============================================================================
# Uses TimeSCape's own plot_gene_single() so the figure matches the per-gene
# style you already have: single-cell expression as a violin at each ZT, the
# per-ZT means, the fitted cosine, and the acrophase marker. Draws a matrix of
# clock genes (rows) × cell subtypes (columns) plus one PNG per panel.
#
#   Rscript 10_phase_plots.R drosophila_braun
# Config at top: which genes, how many subtypes.
# =============================================================================

BENCH_ROOT <- getwd()
source(file.path(BENCH_ROOT, "config.R"))
suppressPackageStartupMessages({
  library(SingleCellExperiment); library(ggplot2)
  ok_pw <- requireNamespace("patchwork", quietly = TRUE)
})
for (f in c("estimate_phaseR.R","run_timescape.R","plot_gene.R","generate_heatmap.R"))
  source(file.path(TIMESCAPE_R_SRC, f))

args <- if (exists("BENCH_ARGS")) BENCH_ARGS else commandArgs(trailingOnly = TRUE)
id   <- if (length(args)) args[1] else "drosophila_braun"

# ---- what to plot -----------------------------------------------------------
# Drosophila core-clock genes (edit for other organisms, e.g. mouse Per1/2 …).
GENES     <- c("per","tim","vri","Pdp1","Clk","cry")
N_SUBTYPES <- 4            # top-N subtypes by cell count; set to Inf for all
USE_VIOLIN <- TRUE

ts_out <- file.path(DIR_RESULTS, id, "timescape")
sce    <- readRDS(file.path(DIR_PREP, paste0(id, ".rds")))
tmeta  <- build_tmeta(sce, zt_col = "ZT_str")
safe   <- function(x) gsub("[^[:alnum:]_]", "_", trimws(x))

# pick subtypes by cell count (skip the pooled "all" if present)
tab <- sort(table(as.character(sce$CellType)), decreasing = TRUE)
tab <- tab[names(tab) != "all"]
subtypes <- names(tab)[seq_len(min(N_SUBTYPES, length(tab)))]
message("Subtypes: ", paste(subtypes, collapse = ", "))

figdir <- file.path(DIR_FIG, id, "phase"); dir.create(figdir, TRUE, TRUE)

one_panel <- function(ct, gene) {
  outdir_ct <- file.path(ts_out, safe(ct))
  tryCatch({
    p <- plot_gene_single(tmeta = tmeta, cust_cells = ct, period12 = OPT$period12,
                          cust_gene = gene, print_scdata = TRUE, sce = sce,
                          celltype_col = "CellType", zt_col = "ZT_str",
                          use_violin = USE_VIOLIN, outdir = outdir_ct)
    ggsave(file.path(figdir, paste0(safe(ct), "__", gene, ".png")),
           p, width = 4, height = 3.2, dpi = 150)
    p + ggtitle(paste0(ct, " — ", gene)) +
        theme(legend.position = "none", plot.title = element_text(size = 8))
  }, error = function(e) {
    message("  skip ", ct, "/", gene, ": ", conditionMessage(e)); NULL
  })
}

# build the grid: rows = genes, cols = subtypes
plots <- list()
for (g in GENES) for (ct in subtypes) plots[[paste(g, ct)]] <- one_panel(ct, g)
plots <- Filter(Negate(is.null), plots)
message("Made ", length(plots), " panels -> ", figdir)

if (ok_pw && length(plots)) {
  grid <- patchwork::wrap_plots(plots, ncol = length(subtypes))
  ggsave(file.path(DIR_FIG, paste0(id, "_phase_clock_matrix.pdf")), grid,
         width = 3.4 * length(subtypes), height = 2.8 * length(GENES), limitsize = FALSE)
  message("Grid -> figures/", id, "_phase_clock_matrix.pdf")
} else if (!ok_pw) {
  message("Install 'patchwork' for the combined grid; individual PNGs are in ", figdir)
}
