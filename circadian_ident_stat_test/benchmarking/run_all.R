# =============================================================================
# run_all.R  —  convenience driver for the whole benchmark
# =============================================================================
# Runs the pipeline end-to-end for the practical-minimum dataset set.
# For a real run you will usually invoke the numbered scripts individually so
# you can inspect data/raw/<id>/ and complete the CELL TYPE blocks in 02.
#   Rscript run_all.R
# =============================================================================

BENCH_ROOT <- getwd()
steps <- c(
  "01_download_datasets.R",
  "02_prepare_singlecell.R",
  "04_run_timescape.R",
  "05_pseudobulk_baselines.R",
  "05b_pseudobulk_timing.R",
  "08_braun_comparison.R",
  "09_summarize_and_figures.R"
)
for (s in steps) {
  message("\n############################################################")
  message("# ", s)
  message("############################################################")
  arg <- ""   # active datasets only (config ACTIVE_SC: Drosophila + aorta); no PRACTICAL_MIN pull
  status <- system2("Rscript", c(s, arg))
  if (status != 0) {
    message("!! ", s, " exited with status ", status,
            " — fix before continuing (see logs). Stopping.")
    break
  }
}
