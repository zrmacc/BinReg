# Purpose: Activation (inverse-link) functions for binary regression models.
# Updated: 2026-03-06.

#' Inverse Link (Activation) for Binary Regression
#'
#' Evaluates the inverse link function \eqn{\mu = g^{-1}(\eta)}, i.e. the fitted
#' probability \eqn{P(Y=1 \mid \eta)} for the given link (logistic, probit, or robit).
#'
#' @param h Linear predictor \eqn{\eta} (vector or scalar).
#' @param model Link name: \code{"logistic"}, \code{"probit"}, or \code{"robit"}.
#' @param df Degrees of freedom for the robit link (required when \code{model == "robit"}).
#'
#' @return A vector of fitted probabilities with the same length as \code{h}.
#'
#' @keywords internal
ActBinReg <- function(h, model, df = NULL) {
  if (model == "logistic") {
    out <- stats::plogis(q = h)
  } else if (model == "probit") {
    out <- stats::pnorm(q = h)
  } else if (model == "robit") {
    out <- stats::pt(q = h, df = df)
  }
  return(out)
}
