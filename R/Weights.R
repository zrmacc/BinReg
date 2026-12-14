# Purpose: IRLS weights for binary regression models.
#
# Updated: 2026-03-06.

#' IRLS Weights for Binary Regression
#'
#' Computes the IRLS weight for each observation: \eqn{w = \delta^2 / (\mu(1-\mu))}
#' in link-specific form (logistic, probit, or robit).
#'
#' @param h Linear predictor \eqn{\eta} (vector or scalar).
#' @param model Link name: \code{"logistic"}, \code{"probit"}, or \code{"robit"}.
#' @param df Degrees of freedom for the robit link (required when \code{model == "robit"}).
#'
#' @return A vector of positive weights with the same length as \code{h}.
#'
#' @keywords internal
WeightBinReg <- function(h, model, df = NULL) {
  delta <- DeltaBinReg(h = h, model = model, df = df)
  if (model == "logistic") {
    out <- delta
  } else {
    mu <- ActBinReg(h = h, model = model, df = df)
    out <- (delta^2) / (mu * ActBinReg(h = -h, model = model, df = df))
  }
  return(out)
}
