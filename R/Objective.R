# Purpose: Log-likelihood (objective) function for binary regression models.
# Updated: 2026-03-06.

#' Bernoulli Log-Likelihood for Binary Regression
#'
#' Computes the log-likelihood \eqn{\sum_i [y_i \log \mu_i + (1-y_i)\log(1-\mu_i)]}
#' where \eqn{\mu_i = g^{-1}(h_i)} for the specified link.
#'
#' @param y Binary outcome vector (0/1).
#' @param h Linear predictor \eqn{\eta} (same length as \code{y}).
#' @param model Link name: \code{"logistic"}, \code{"probit"}, or \code{"robit"}.
#' @param df Degrees of freedom for the robit link (required when \code{model == "robit"}).
#'
#' @return Scalar log-likelihood value.
#'
#' @keywords internal
QBinReg <- function(y, h, model, df = NULL) {
  key_0 <- (y == 0)
  key_1 <- !(key_0)
  h_0 <- h[key_0]
  h_1 <- h[key_1]
  if (model == "logistic") {
    out <- sum(stats::plogis(h_1, log.p = TRUE, lower.tail = TRUE)) +
      sum(stats::plogis(h_0, log.p = TRUE, lower.tail = FALSE))
  } else if (model == "probit") {
    out <- sum(stats::pnorm(h_1, log.p = TRUE, lower.tail = TRUE)) +
      sum(stats::pnorm(h_0, log.p = TRUE, lower.tail = FALSE))
  } else if (model == "robit") {
    out <- sum(stats::pt(q = h_1, df = df, log.p = TRUE, lower.tail = TRUE)) +
      sum(stats::pt(q = h_0, df = df, log.p = TRUE, lower.tail = FALSE))
  }
  return(out)
}
