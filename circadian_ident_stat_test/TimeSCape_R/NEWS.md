# TimeSCapeR 0.2.0

First packaged release.

* Core detection: per-gene cosinor rhythm fitting within each annotated cell
  type (`run_timescape()`), with an F-test and a population-level
  mean-concordance test, and Benjamini-Hochberg adjustment.
* Effect-size curation: a per-timepoint detection floor and an amplitude floor
  to turn candidate calls into confident candidates.
* Visualization: single-gene plots (`plot_gene_single()`), z-scored heatmaps
  (`generate_heatmap()`), and acrophase polar plots (`plot_clock_acrophase()`).
* Phase-resolved pathway rhythm analysis: `pull_genesets()`,
  `phase_bin_analysis()`, `auc_score_cells()`, `pathway_cosinor()`,
  `plot_pathway_single()`, and `write_pathway_results()`.
* Shiny graphical interface: `TimeSCape_GUI()`, including a Pathway Rhythm tab,
  large-file upload, and an output-folder picker.
* Equivalent implementations in MATLAB, R, and Python (numerically consistent to
  within 0.1% of predicted rhythmic genes).
