# Purpose: Shared constants and validation helpers for binary regression.
# Updated: 2026-03-06.

#' Allowed link names for binary regression.
#'
#' Used internally for input validation across FitBinReg, ScoreBinReg, and GenBinReg.
#'
#' @keywords internal
.BinRegModels <- c("logistic", "probit", "robit")

#' Validate model and df arguments.
#'
#' Stops with an error if \code{model} is not one of \code{.BinRegModels} or if
#' \code{model == "robit"} and \code{df} is \code{NULL}.
#'
#' @param model Link name.
#' @param df Degrees of freedom (required when \code{model == "robit"}).
#'
#' @return \code{invisible(NULL)}.
#'
#' @keywords internal
.ValidateModelDF <- function(model, df) {
  if (!(model %in% .BinRegModels)) {
    stop("Select model from among: logistic, probit, robit.")
  }
  if ((model == "robit") && is.null(df)) {
    stop("If using the robit model, specify degrees of freedom.")
  }
  return(invisible(NULL))
}
