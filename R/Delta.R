# Purpose: Delta (derivative of inverse-link) for binary regression models.
# Updated: 2026-03-06.

#' Derivative of Inverse Link (Delta) for Binary Regression
#'
#' Evaluates \eqn{\partial \mu / \partial \eta}, the derivative of the inverse link,
#' used in IRLS for the working response and weights.
#'
#' @param h Linear predictor \eqn{\eta} (vector or scalar).
#' @param model Link name: \code{"logistic"}, \code{"probit"}, or \code{"robit"}.
#' @param df Degrees of freedom for the robit link (required when \code{model == "robit"}).
#'
#' @return A vector of derivatives with the same length as \code{h}.
#'
#' @keywords internal
DeltaBinReg <- function(h, model, df = NULL) {
  if (model == "logistic") {
    out <- stats::dlogis(x = h)
  } else if (model == "probit") {
    out <- stats::dnorm(x = h)
  } else if (model == "robit") {
    out <- stats::dt(x = h, df = df)
  }
  return(out)
}
