#' Identify differentially methylated CpGs (DMCs)
#'
#' Selects top CpG sites based on Wilcoxon rank-sum test and variance in tumor samples.
#'
#' @param tumor.data Tumor methylation data.
#' @param normal.data Normal methylation data.
#' @param n_top Number of top DMCs to return. Default is 1000.
#'
#' @return A character vector of CpG site names (row names).
#' @export
#'
#' @keywords internal
get_iDMC <- function(tumor.data, normal.data, n_top = 1000) {

  all.dat <- cbind(tumor.data, normal.data)
  tumor.sample <- colnames(tumor.data)
  normal.sample <- colnames(normal.data)

  # 应用秩和检验 (调用内部函数 myRanksum)
  ranksum.pval <- apply(all.dat, 1, function(x) {
    myRanksum(x, tumor.sample, normal.sample)
  })

  # 计算肿瘤样本中的方差
  tumor.var <- apply(tumor.data, 1, function(x) var(x, na.rm = TRUE))

  out <- data.frame(ranksum.pval, tumor.var)
  out <- out[!is.na(out$ranksum.pval), ] # 去除NA

  # 筛选方差 >= 0.005 的位点
  cDMC <- out[out$tumor.var >= 0.005, ]

  if(nrow(cDMC) < n_top) {
    warning("Fewer than ", n_top, " DMCs found. Returning all available (", nrow(cDMC), ").")
    n_top <- nrow(cDMC)
  }

  # 取p值最小的前 n_top 个
  idx <- order(cDMC$ranksum.pval, decreasing = FALSE)[1:n_top]
  iDMC <- rownames(cDMC)[idx]

  return(iDMC)
}
