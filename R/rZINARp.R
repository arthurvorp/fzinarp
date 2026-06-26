#' @title ZINAR(p) time series generator
#'
#' @description This function generates a time series following a ZINAR(p) process.
#'
#' @param n Length of the time series.
#' @param alpha Vector containing the autoregressive parameters of the series. All elements in alpha must be in (0,1) and sum up to 1.
#' @param mu Location parameter of the distribution of the innovations. If Poisson or ZIP, mu is equivalent to lambda .This parameter must be non-negative.
#' @param phi Dispersion parameter of the distribution of the innovations. Available only for distributions NB, ZINB, PIG and ZIPIG.
#' @param rho Zero inflated parameter (i.e., probability of strucutral zeros of the innovations). Rho must be in [0,1]; this function will return an INAR(p) process if rho = 0 (default).
#' @param family Distribution of the innovations. Must be "Pois" for Poisson, "NB" for Negative Binomial or "PIG" for Poisson Inverse Gaussian.
#'
#' @return Returns a numeric vector representing realizations of a ZINAR(p) process.
#'
#' @references Bertail, P., Garay, A. M., Medina, F. L., & Jales, I. C. (2024). A maximum likelihood and regenerative bootstrap approach for estimation and forecasting of INAR (p) processes with zero-inflated innovations. Statistics, 58(2), 336-363.
#'
#' @export

rZINARp <- function(n,alpha,mu,phi=NULL,rho=0,family){

  if(!(is.numeric(n))) stop("length of the sample must be numeric")
  if(length(n) != 1) stop("length of the sample must be a single value")
  if(n%%1 != 0 | n < 1) stop("length of the sample must be a positive integer")

  if(!(is.numeric(alpha))) stop("alpha must be numeric")
  if(length(alpha) < 1) stop("alpha must have length greater than zero")
  if(sum(alpha) >= 1) stop("sum of alphas must be less than 1")
  if(any(alpha < 0 | alpha > 1)) stop("all values of alpha must be between 0 and 1")

  if(!(is.numeric(rho))) stop("rho must be numeric")
  if(length(rho) != 1) stop("rho must be a single value")
  if(rho < 0 | rho >= 1) stop("rho must be a value between 0 and 1")

  if(family == "Pois" & !(is.null(phi))) stop("parameter phi is not available for Poisson distribution")
  if(family %in% c("NB", "PIG") & (is.null(phi))) stop("missing value for phi")

  if(!(is.numeric(mu))) stop("mu must be numeric")
  if(length(mu) != 1) stop("mu must be a single value")
  if(mu < 0) stop("mu must be a non-negative value")

  if(!(is.null(phi))){
    if(!(is.numeric(phi))) stop("phi must be numeric")
    if(length(phi) != 1) stop("phi must be a single value")
    if(phi <= 0) stop("phi must be a positive value")
  }

  if(!(family %in% c("Pois", "NB", "PIG"))) stop("innovation family must be 'Pois' for Poisson, 'NB' for Negative Binomial or 'PIG' for Poisson Inverse Gaussian")


  result = rzinar(n = n, alpha = alpha, mu = mu, phi = phi, rho = rho, family = family)

  return(result)
}
