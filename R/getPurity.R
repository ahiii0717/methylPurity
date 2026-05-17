#' Estimate tumor purity using DNA methylation data
#'
#' This function estimates the purity of tumor samples by analyzing the
#' bimodal distribution of beta values at differentially methylated CpGs (DMCs).
#'
#' @param tumor.data A matrix or data frame of methylation data (beta values) for tumor samples.
#'   Rows are CpG sites, columns are samples.
#' @param normal.data A matrix or data frame of methylation data for normal samples.
#'   Rows are CpG sites, columns are samples.
#'
#' @return A named numeric vector of estimated tumor purity for each tumor sample.
#' @export
#'
#' @examples
#' \dontrun{
#' # Assuming your data is loaded as 'betaMatrix'
#' # tumor_samples <- betaMatrix[, 1:5]
#' # normal_samples <- betaMatrix[, 6:10]
#' # purity_estimates <- getPurity(tumor_samples, normal_samples)
#' }
getPurity <- function(tumor.data, normal.data) {

  # 获取样本名
  tumor.sample <- colnames(tumor.data)
  normal.sample <- colnames(normal.data)

  # 步骤1: 识别差异甲基化CpG位点 (DMCs)
  message("Identifying Differentially Methylated CpGs (DMCs)...")
  iDMC <- get_iDMC(tumor.data, normal.data)

  # 步骤2: 构建DMC矩阵并分类超甲基化/低甲基化
  idmc.dat <- data.frame(
    cbind(tumor.data[iDMC, tumor.sample, drop = FALSE],
          normal.data[iDMC, normal.sample, drop = FALSE])
  )
  colnames(idmc.dat) <- c(tumor.sample, normal.sample)

  # 修正原始代码错误: 用减号计算均值差，逻辑值判断高低甲基化
  tumor_means <- rowMeans(idmc.dat[, tumor.sample, drop = FALSE], na.rm = TRUE)
  normal_means <- rowMeans(idmc.dat[, normal.sample, drop = FALSE], na.rm = TRUE)
  idmc.dat$hyper <- tumor_means > normal_means  # TRUE为高甲基化，FALSE为低甲基化

  cat("Calculating tumor purity for each sample ...\n")

  purity <- rep(NA, length(tumor.sample))
  names(purity) <- tumor.sample

  # 步骤3: 对每个肿瘤样本，构建调整后的beta值向量并求峰值
  for(t in tumor.sample) {
    # 核心算法：高甲基化位点用beta，低甲基化位点用1-beta
    beta.adj <- c(
      idmc.dat[idmc.dat$hyper == TRUE, t, drop = TRUE],
      1 - idmc.dat[idmc.dat$hyper == FALSE, t, drop = TRUE]
    )
    pu <- get_peak(beta.adj)
    purity[t] <- pu
  }

  # 修正原始代码错误: 增加返回值
  return(purity)
}
