#' Wilcoxon rank-sum test for one CpG site
#'
#' @param x A numeric vector of methylation values for one CpG across all samples.
#' @param tumor.sample Indices or names of tumor columns in `x`.
#' @param normal.sample Indices or names of normal columns in `x`.
#' @return P-value from the Wilcoxon test, or NA if insufficient data.
#' @keywords internal
myRanksum <- function(x, tumor.sample, normal.sample) {
  tumor_vals <- as.numeric(x[tumor.sample])
  normal_vals <- as.numeric(x[normal.sample])

  tumor_vals <- na.omit(tumor_vals)
  normal_vals <- na.omit(normal_vals)

  if(length(tumor_vals) == 0 || length(normal_vals) == 0) {
    return(NA_real_)
  }

  pval <- suppressWarnings(
    wilcox.test(tumor_vals, normal_vals)$p.value
  )
  return(pval)
}
