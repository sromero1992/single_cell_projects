#' TimeSCapeR: cell-type-resolved circadian rhythm detection from single-cell RNA-seq
#'
#' @keywords internal
#' @importFrom stats coef cor deviance pt quantile setNames
#' @importFrom utils flush.console head object.size packageVersion read.csv tail write.csv
"_PACKAGE"

utils::globalVariables(c(
  "AUC", "Acrophase_24", "Base_Radius", "Cell_Group", "Expr", "Gene_type",
  "Genes", "ZT", "ZT_f", "corr", "pvalue", "pvalue_corr", "weight",
  "x", "xend", "y", "yend"
))
