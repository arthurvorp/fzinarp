#' @title Exploratory plots for ZINAR(p) processes
#'
#' @description Generates four exploratory plots for a univariate time series following ZINAR(p) process: a time series plot, relative frequency bar plot, ACF plot and PACF plot.
#' If you encounter 'figure margins too large', enlarge the graphics device or open a new graphics window before calling the function.
#'
#' @param y Vector of realizations of the time series.
#'
#' @references Bertail, P., Garay, A. M., Medina, F. L., & Jales, I. C. (2024). A maximum likelihood and regenerative bootstrap approach for estimation and forecasting of INAR (p) processes with zero-inflated innovations. Statistics, 58(2), 336-363.
#'
#' @export

epZINARp <- function(y){
  if(!is.numeric(y)) stop("y must be numeric")
  if (any(!is.finite(y))) stop("y must contain only finite values")
  if (sum(y%%1 != 0) > 0 || sum(y < 0) > 0) stop("all values of y must be non-negative integers")

  exp_zinarp(y)
}

