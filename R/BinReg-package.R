# Purpose: Package-level documentation and namespace directives.
#
# Updated: 2026-03-06.

#' @useDynLib BinReg
#' @import Rcpp
NULL

#' BinReg: Binary Regression Models
#'
#' Fits binary regression models (logistic, probit, and robit) via iteratively
#' re-weighted least squares (IRLS). Provides \code{FitBinReg} for estimation,
#' \code{ScoreBinReg} for score tests on subsets of coefficients, and
#' \code{GenBinReg} for simulating binary outcomes. Fitted objects are of class
#' \code{fit} with methods \code{coef}, \code{predict}, \code{residuals}, and
#' \code{vcov}.
#'
#' @author Zachary R. McCaw
#' @keywords internal
"_PACKAGE"
