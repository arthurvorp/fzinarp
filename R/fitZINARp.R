#' @title Parameter estimation for a ZINAR(p) process
#'
#' @description This function fits a ZINAR(p) model to a time series, estimating autoregressive parameters and the parameters of the distribution of the innovations.
#'
#' @param y A discrete non-negative time series.
#' @param p Order of the process.
#' @param family Distribution of the innovations. Must be "Pois" if Poisson, "NB" if Negative Binomial or "PIG" if Poisson Inverse Gaussian.
#' @param model Must be "zinar" if the innovations have ZI distribution, and "inar" otherwise.
#' @param initial Initial values of the parameters estimates. Must be a vector containing, respectively, the autoregressive parameters and the distribution of the innovations' parameters. If not provided, method-of-moments estimates are used as starting values.
#' @param tol Tolerance for the convergence of the algorithm. Default is 1e-4.
#' @param iter Maximum number of iterations of the algorithm. Default is 1000.
#'
#' @return Returns a named list containing:
#' \itemize{
#'   \item alpha: Vector of estimated autoregressive parameters of length p.
#'   \item rho: Estimated zero-inflation parameter.
#'   \item mu: Estimated mean parameter of the innovation distribution.
#'   \item phi: Estimated dispersion parameter (only if family is "NB" or "PIG").
#'   \item aicm: Modified AIC model selection criterion.
#'   \item bicm: Modified BIC model selection criterion.
#' }
#'
#' @references Bertail, P., Garay, A. M., Medina, F. L., & Jales, I. C. (2024). A maximum likelihood and regenerative bootstrap approach for estimation and forecasting of INAR (p) processes with zero-inflated innovations. Statistics, 58(2), 336-363.
#'
#' @export

fitZINARp <- function(y,p,family,model="zinar",initial=NULL,tol=1e-4,iter=1000){
  if(!is.numeric(y)) stop("y must be numeric")
  if (any(!is.finite(y))) stop("y must contain only finite values")
  if (sum(y%%1 != 0) > 0 || sum(y < 0) > 0) stop("all values of y must be non-negative integers")

  if(!(is.numeric(p))) stop("p must be numeric")
  if(length(p) != 1) stop("p must be a single value")
  if(abs(p - round(p)) > 1e-8) stop("p must be an integer")
  if(p <= 0) stop("p must be positive")

  if(!(family %in% c("Pois", "NB", "PIG"))) stop("innovation family must be 'Pois' for Poisson, 'NB' for Negative Binomial or 'PIG' for Poisson Inverse Gaussian")

  if(!model %in% c("inar", "zinar")) stop("model must be 'inar' or 'zinar'")

  if(family == "Pois") {
    k <- 1
  } else {
    k <- 2
  }
  expected_length <- p + 1 + k
  if(!(is.null(initial))){
    if(!(is.numeric(initial))) stop("initial values must be numeric")
    if(length(initial) != expected_length) stop("dimension of initial parameters does not correspond to the model specification")
  }

  if(!(is.numeric(tol))) stop("tol must be numeric")
  if(length(tol) != 1) stop("tol must be a single value")
  if(tol <= 0) stop("tol must be positive")

  if(!(is.numeric(iter))) stop("iter must be numeric")
  if(length(iter) != 1) stop("iter must be a single value")
  if(abs(iter - round(iter)) > 1e-8) stop("iter must be an integer")
  if(iter <= 0) stop("iter must be positive")


  result <- EM(y=y,p=p,family=family,model=model,initial=initial,tol=tol,iter=iter)

  return(result)
}
