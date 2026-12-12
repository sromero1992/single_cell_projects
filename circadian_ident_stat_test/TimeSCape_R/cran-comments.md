# cran-comments

## Test environments
* local: <your OS>, R <version>
* win-builder: <devel and release>   (run devtools::check_win_devel())
* R-hub: <platforms>

## R CMD check results
0 errors | 0 warnings | 0 notes
(Fill in after running: rcmdcheck::rcmdcheck(args = "--as-cran").)

## Dependencies / choice of repository
TimeSCape builds on Bioconductor infrastructure: `SingleCellExperiment` is a
required import, and the optional pathway module uses `clusterProfiler`,
`AUCell`, and `BiocParallel`. Because required dependencies live on
Bioconductor, Bioconductor (not CRAN) may be the appropriate host for this
package; it is also distributed via GitHub alongside the methods paper. If
submitting to CRAN, confirm that all hard dependencies resolve on the CRAN
check machines or restructure Bioconductor dependencies into Suggests with
runtime `requireNamespace()` guards (the pathway module already uses these
guards).

## Notes
* Example and vignette code that requires a single-cell time-course object is
  not evaluated (wrapped with `eval = FALSE` / `\dontrun{}`); it is provided for
  documentation.
* The Shiny application is shipped under `inst/shiny/` and launched with
  `TimeSCape_GUI()`.
