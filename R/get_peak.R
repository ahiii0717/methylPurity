#' Find the peak (mode) of a density distribution
#'
#' @param dat A numeric vector.
#' @return The value at which the kernel density estimate is maximized.
#' @export
get_peak <- function(dat) {
  dat <- na.omit(dat)
  if(length(dat) < 2) return(NA_real_)
  d <- density(dat, na.rm = TRUE, kernel = "gaussian")
  return(d$x[which.max(d$y)])
}
