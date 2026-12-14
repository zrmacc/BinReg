# Purpose: Master fitting function for binary regression.
# Updated: 2026-03-06.

#' Coefficient table for FitBinReg
#'
#' Builds a data frame of coefficient names, point estimates, SEs, confidence
#' limits, and Wald p-values from the inverse information matrix.
#'
#' @param coef_names Character vector of coefficient names.
#' @param b_1 Numeric vector of point estimates.
#' @param j_inv Inverse of the observed information matrix.
#' @param sig Significance level for confidence intervals.
#'
#' @return Data frame with columns \code{Coeff}, \code{Point}, \code{SE},
#'   \code{lower}, \code{upper}, \code{p}.
#'
#' @keywords internal
.CoeffFrame <- function(coef_names, b_1, j_inv, sig) {
  se <- sqrt(diag(j_inv))
  out <- data.frame(coef_names, b_1, se)
  colnames(out) <- c("Coeff", "Point", "SE")
  z <- stats::qnorm(1 - sig / 2)
  out$lower <- out$Point - z * out$SE
  out$upper <- out$Point + z * out$SE
  out$p <- 2 * stats::pnorm(abs(out$Point / out$SE), lower.tail = FALSE)
  return(out)
}

#' Input Checks for FitBinReg
#'
#' Validates arguments for \code{FitBinReg}: \code{y} must be numeric, \code{x}
#' must be a matrix (or is replaced by an intercept-only matrix if \code{NULL}),
#' \code{model} must be one of the allowed links, and \code{df} must be supplied
#' when \code{model == "robit"}. Stops with an error if any check fails.
#'
#' @param y Outcome vector (must be numeric; used to get length for default \code{x}).
#' @param x Model matrix or \code{NULL}; if \code{NULL}, replaced by a single
#'   intercept column.
#' @param model Link name: \code{"logistic"}, \code{"probit"}, or \code{"robit"}.
#' @param df Degrees of freedom for robit (required when \code{model == "robit"}).
#'
#' @return The validated model matrix \code{x} (possibly the default intercept-only matrix).
#'
#' @keywords internal
.InputCheck <- function(y, x, model, df) {
  if (!is.numeric(y)) {
    stop("A numeric vector is expected for y.")
  }
  n <- length(y)
  if (is.null(x)) {
    x <- array(1, dim = c(n, 1))
    colnames(x) <- "int"
  }
  if (!is.matrix(x)) {
    stop("A numeric matrix is expected for x.")
  }
  if (nrow(x) != n || !is.numeric(x) || any(!is.finite(x)) ||
      !n || any(!y %in% 0:1)) stop("Supply a finite design and one binary outcome per row.")
  .ValidateModelDF(model = model, df = df)
  return(x)
}

#' Fit Binary Regression Model
#'
#' Estimates regression coefficients for a binary outcome using iteratively
#' re-weighted least squares (IRLS). Supports logistic, probit, and robit link
#' functions. Returns an object of class \code{fit} containing point estimates,
#' standard errors, confidence intervals, and Wald p-values.
#'
#' @param y Binary outcome vector (0/1).
#' @param x Numeric model matrix; include an intercept column. If \code{NULL}, an
#'   intercept-only model is used.
#' @param model Link function: \code{"logistic"}, \code{"probit"}, or \code{"robit"}.
#' @param offset Optional offset added to the linear predictor (length 1 or \code{length(y)}).
#' @param df Degrees of freedom for the robit model (required when \code{model == "robit"}).
#' @param sig Significance level for confidence intervals (default 0.05).
#' @param eps Convergence tolerance for IRLS: iteration stops when the increase in
#'   log-likelihood is below this value (default \code{1e-8}).
#' @param maxit Maximum number of IRLS iterations (default 10).
#' @param report If \code{TRUE}, report fitting progress (currently unused; reserved for future use).
#'
#' @return An object of class \code{fit} with slots \code{Model}, \code{Df},
#'   \code{Coefficients}, \code{Eta}, \code{Information}, and \code{Residuals}.
#'
#' @export
#' @examples
#' \dontrun{
#' set.seed(100)
#' x <- cbind(1, matrix(stats::rnorm(3e3), nrow = 1e3))
#' b <- c(1, -1, 1, 0)
#' y <- GenBinReg(x, b, model = "logistic")
#' M <- FitBinReg(y, x, model = "logistic")
#' y <- GenBinReg(x, b, model = "probit")
#' M <- FitBinReg(y, x, model = "probit")
#' y <- GenBinReg(x, b, model = "robit", df = 5)
#' M <- FitBinReg(y, x, model = "robit", df = 5)
#' }
FitBinReg <- function(
    y,
    x = NULL,
    model = "logistic",
    offset = 0,
    df = NULL,
    sig = 0.05,
    eps = 1e-8,
    maxit = 10,
    report = TRUE
) {
  x <- .InputCheck(y = y, x = x, model = model, df = df)

  # Run IRLS in C++ and extract coefficient estimates, linear predictors, information, and residuals.
  fit <- FitBinRegIRLS(
    y = y,
    x = x,
    model = model,
    df = if (is.null(df)) 0 else df,
    offset = offset,
    maxit = maxit,
    eps = eps
  )
  b_1 <- as.numeric(fit$beta)
  h_1 <- as.numeric(fit$eta)
  j <- fit$information
  e <- as.numeric(fit$residuals)

  # Build coefficient table with SEs, CIs, and Wald p-values.
  j_inv <- MatInv(j)
  if (is.null(colnames(x))) {
    colnames(x) <- paste0("x", seq(1, ncol(x)))
  }
  coeff_frame <- .CoeffFrame(
    coef_names = colnames(x),
    b_1 = b_1,
    j_inv = j_inv,
    sig = sig
  )

  # Construct and return the fit object.
  out <- methods::new(
    Class = "fit",
    Model = model,
    Df = list("df" = df),
    Coefficients = coeff_frame,
    Eta = h_1,
    Information = j,
    Residuals = e
  )
  return(out)
}
