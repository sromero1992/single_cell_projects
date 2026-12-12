# =============================================================================
# config.R  —  TimeSCape benchmarking: central configuration
# =============================================================================
# Single source of truth for paths, dataset accessions, ZT metadata, and
# analysis options. Every other script does `source("config.R")` first.
#
# Accessions marked  [VERIFIED]  were confirmed from the paper's data-
# availability section (Sep 2026). Ones marked  [CHECK]  are taken from the
# reference compilation and should be confirmed against the record before a
# final run. Nothing here downloads anything — see 01_download_datasets.R.
# =============================================================================

# ---- 0. Root paths ----------------------------------------------------------
# BENCH_ROOT is the benchmarking/ folder itself. Everything else hangs off it.
if (!exists("BENCH_ROOT")) {
  BENCH_ROOT <- tryCatch(
    dirname(normalizePath(sys.frame(1)$ofile)),   # when sourced
    error = function(e) getwd()                    # when pasted interactively
  )
}

# TimeSCape R package source (the R/ folder shipped with the project).
# Adjust if you move this folder relative to the TimeSCape_R package.
TIMESCAPE_R_SRC <- normalizePath(
  file.path(BENCH_ROOT, "..", "circadian_ident_stat_test", "TimeSCape_R", "R"),
  mustWork = FALSE
)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

DIR_DATA    <- file.path(BENCH_ROOT, "data")        # raw + prepared datasets
DIR_RAW     <- file.path(DIR_DATA,   "raw")         # untouched GEO downloads
DIR_PREP    <- file.path(DIR_DATA,   "prepared")    # standardized .rds objects
DIR_RESULTS <- file.path(BENCH_ROOT, "results")     # TimeSCape + baseline output
DIR_FIG     <- file.path(BENCH_ROOT, "figures")     # summary figures
DIR_LOG     <- file.path(BENCH_ROOT, "logs")

for (d in c(DIR_DATA, DIR_RAW, DIR_PREP, DIR_RESULTS, DIR_FIG, DIR_LOG))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Analysis options ----------------------------------------------------
OPT <- list(
  period12       = FALSE,   # FALSE = 24-h circadian
  norm_str       = "lib_size",
  n_workers      = 4L,      # parallel gene-block workers in run_timescape()
  n_perm         = 200L,    # permutations for empirical FDR (07)
  alpha          = 0.05,    # nominal per-test significance
  seed           = 1L,
  # A gene is a TimeSCape "confident" call iff BOTH raw p < alpha:
  ts_call        = function(T1, a = 0.05) T1$pvalue < a & T1$pvalue_corr < a,
  # Baseline (meta2d) rhythm call on pseudobulk / bulk:
  meta_call      = function(df, a = 0.05, col = "meta2d_BH.Q") df[[col]] < a
)

# ---- 2. Dataset registry ----------------------------------------------------
# Each entry drives download (01), preparation (02/03), and analysis (04-08).
#
# fields:
#   id         short handle used for folders / filenames
#   gse        GEO series accession (NA if hosted elsewhere)
#   kind       "sc" single-cell/nucleus  |  "bulk"
#   organism / tissue
#   zt_hours   the ZT collection hours present in the series
#   role       what this dataset tests in the benchmark
#   loader     name of the per-dataset loader function in helpers (02/03);
#              "generic_10x" / "generic_matrix" / "generic_h5" cover most cases,
#              a custom name means a bespoke loader is needed (see TODO in 02).
#   pair       id of the matched bulk dataset for concordance (sc entries only)
#   status     "VERIFIED" or "CHECK"

DATASETS <- list(

  # ---- single-cell / single-nucleus time courses (known ZT) ----------------
  drosophila_braun = list(
    id = "drosophila_braun", gse = "GSE157504", kind = "sc",
    organism = "Drosophila", tissue = "clock neurons / brain",
    zt_hours = c(0, 3, 6, 9, 12, 15, 18, 21),
    role = "Exact set used by Xu/Braun 2024 — direct prior-art comparison (08).",
    loader = "percell_csv", pair = NA, status = "CHECK",
    annot = list(url = "https://raw.githubusercontent.com/rosbashlab/scRNA_seq_clock_neurons/main/clock_neurons_annotation.csv",
                 id_col = 1, label_col = "Idents")),

  scn_wen = list(
    id = "scn_wen", gse = "GSE117295", kind = "sc",
    organism = "mouse", tissue = "SCN",
    zt_hours = c(0, 6, 12, 18),   # CT time course; confirm exact CTs on download
    role = "Central-clock reference; pairs with SCN bulk for concordance.",
    loader = "percell_csv", pair = "scn_bulk", status = "CHECK"),

  aorta_tempo = list(
    id = "aorta_tempo", gse = "GSE206583", kind = "sc",
    organism = "mouse", tissue = "aorta (SMC, fibroblast, macrophage, endo)",
    zt_hours = c(0, 6, 12, 18),
    role = "Dataset Tempo was benchmarked on; ideal Tempo comparison.",
    loader = "generic_10x", pair = NA, status = "VERIFIED", external = TRUE),

  dermis_duan = list(
    id = "dermis_duan", gse = "GSE223109", kind = "sc",
    organism = "mouse", tissue = "skin / dermis (fibroblasts vs immune)",
    zt_hours = c(0, 4, 8, 12, 16, 20),  # confirm on download
    role = "Built-in cell-type heterogeneity; matches skin bulk.",
    loader = "generic_10x", pair = "skin_bulk", status = "CHECK"),

  liver_droin = list(
    id = "liver_droin", gse = "GSE145197", kind = "sc",
    organism = "mouse", tissue = "liver hepatocytes (zonation)",
    zt_hours = c(0, 6, 12, 18),
    role = "First scRNA-seq circadian in transient states; space x time.",
    loader = "generic_matrix", pair = NA, status = "VERIFIED"),

  liver_multiome_tamu = list(
    id = "liver_multiome_tamu", gse = "GSE288579", kind = "sc",
    organism = "mouse", tissue = "liver (snRNA + ATAC multiome, ~33k cells)",
    zt_hours = c(2, 6, 10, 14, 18, 22),
    role = "Variability/bursting dataset; rhythmic mean & non-zero fraction.",
    loader = "generic_10x", pair = NA, status = "VERIFIED"),

  # GSE292219 is PRIVATE (embargoed until Mar 2029) — not downloadable. Kept for
  # provenance; excluded from selection so runs don't fail on it.
  liver_veltri = list(
    id = "liver_veltri", gse = "GSE292219", kind = "sc",
    organism = "mouse", tissue = "liver scRNA-seq",
    zt_hours = c(0, 4, 8, 12, 16, 20),
    role = "Additional liver option — UNAVAILABLE (GEO embargo to 2029).",
    loader = "generic_10x", pair = NA, status = "UNAVAILABLE"),

  # ---- matched bulk / microarray time courses ------------------------------
  scn_bulk = list(
    id = "scn_bulk", gse = "GSE157077", kind = "bulk",
    organism = "mouse", tissue = "SCN",
    zt_hours = NA,  # read from series matrix on download
    role = "Matched bulk for SCN pseudobulk concordance (06).",
    loader = "generic_series_matrix", pair = "scn_wen", status = "CHECK"),

  skin_microarray = list(
    id = "skin_microarray", gse = "GSE38622", kind = "bulk",
    organism = "mouse", tissue = "skin",
    zt_hours = NA,
    role = "Cross-platform skin bulk reference.",
    loader = "generic_series_matrix", pair = "dermis_duan", status = "CHECK"),

  skin_bulk = list(
    id = "skin_bulk", gse = "GSE83855", kind = "bulk",
    organism = "mouse", tissue = "skin",
    zt_hours = NA,
    role = "Matched bulk test for the dermis pseudobulk (06).",
    loader = "generic_series_matrix", pair = "dermis_duan", status = "CHECK"),

  atlas_zhang = list(
    id = "atlas_zhang", gse = "GSE54650", kind = "bulk",
    organism = "mouse", tissue = "12 organs, 2-h resolution",
    zt_hours = seq(18, 64, by = 2),  # CT18..CT64 in the Zhang 2014 atlas
    role = "Standard bulk reference for clock-gene sets & meta2d validation.",
    loader = "generic_series_matrix", pair = NA, status = "CHECK")
)

# The "practical minimum" the reference doc recommends: three organisms/tissues,
# ground-truth ZT, the direct prior-art comparison, and a variability dataset.
PRACTICAL_MIN <- c("drosophila_braun", "scn_wen", "liver_multiome_tamu",
                   "scn_bulk")

# Convenience selectors -------------------------------------------------------
# Active benchmark set — the software paper uses ONLY these two (aorta + Drosophila).
# Other DATASETS entries are kept for reference but are not pulled or analyzed.
ACTIVE_SC <- c("drosophila_braun", "aorta_tempo")
sc_datasets   <- function() Filter(function(x) x$kind == "sc" && (x$id %in% ACTIVE_SC) && (is.null(x$status) || x$status != "UNAVAILABLE"), DATASETS)
bulk_datasets <- function() list()   # bulk comparison removed from the aorta + Drosophila benchmark

# A canonical core-clock gene panel used as a positive control across species
# (mouse symbols; the Drosophila loader maps to per, tim, Clk, cyc, cry, vri, Pdp1).
CLOCK_GENES <- c("Arntl","Bmal1","Clock","Npas2","Per1","Per2","Per3",
                 "Cry1","Cry2","Nr1d1","Nr1d2","Rora","Rorc","Dbp",
                 "Nfil3","Ciart","Tef","Hlf","Bhlhe40","Bhlhe41")

message("config.R loaded. BENCH_ROOT = ", BENCH_ROOT)
message("  single-cell datasets: ", paste(names(sc_datasets()),   collapse = ", "))
message("  bulk datasets       : ", paste(names(bulk_datasets()), collapse = ", "))
