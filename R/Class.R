#' Fit Object for Binary Regression
#'
#' S4 class returned by \code{FitBinReg}. Holds the fitted model, coefficient
#' table (point estimates, SEs, CIs, Wald p-values), linear predictors, observed
#' information matrix, and raw residuals.
#'
#' @slot Model Character: link name (\code{"logistic"}, \code{"probit"}, or \code{"robit"}).
#' @slot Df List with element \code{df}; used for robit (degrees of freedom), \code{NULL} otherwise.
#' @slot Coefficients Data frame with columns \code{Coeff} (name), \code{Point}, \code{SE},
#'   \code{lower}, \code{upper}, and \code{p}.
#' @slot Eta Numeric vector of fitted linear predictors \eqn{x_i'\hat{\beta}}.
#' @slot Information Numeric matrix: observed information (negative Hessian) at the MLE.
#' @slot Residuals Numeric vector of raw residuals \eqn{y_i - \hat{\mu}_i}.
#'
#' @name fit-class
#' @rdname fit-class
#' @exportClass fit
methods::setClass(
  Class = "fit",
  representation = representation(
    Model = "character",
    Df = "list",
    Coefficients = "data.frame",
    Eta = "vector",
    Information = "matrix",
    Residuals = "vector"
  )
)


#' Print a Fitted Binary Regression Model
#'
#' Displays the model type and a rounded coefficient table (point, SE, CI, p-value).
#'
#' @param x An object of class \code{fit}.
#' @param ... Unused.
#'
#' @return \code{invisible(NULL)}.
#'
#' @export
print.fit <- function(x, ...) {
  round_aux <- function(v) {
    if (is.numeric(v)) {
      return(signif(v, digits = 3))
    } else {
      return(v)
    }
  }
  coeff_frame <- x@Coefficients
  coeff_frame[] <- lapply(coeff_frame, round_aux)
  cat(paste0("Fitted ", x@Model, " Model"))
  if (x@Model == "robit") {
    cat(paste0(" with ", x@Df$df, " degrees of freedom\n"))
  } else {
    cat("\n")
  }
  cat("Estimated Coefficients:\n")
  print(coeff_frame)
  cat("\n")
  return(invisible(NULL))
}


#' Show a Fitted Binary Regression Model
#'
#' Method for \code{show}; calls \code{print.fit}.
#'
#' @param object An object of class \code{fit}.
#'
#' @return \code{invisible(NULL)}.
#'
#' @rdname fit-method
methods::setMethod(
  f = "show",
  signature = c(object = "fit"),
  definition = function(object) {
    print.fit(x = object)
    return(invisible(NULL))
  }
)


#' Extract Coefficients from a Fitted Binary Regression Model
#'
#' Returns the estimated regression coefficients (point estimates) as a named vector.
#'
#' @param object An object of class \code{fit}.
#' @param ... Unused.
#'
#' @return Named numeric vector of coefficient estimates.
#'
#' @export
coef.fit <- function(object, ...) {
  b <- object@Coefficients$Point
  names(b) <- object@Coefficients$Coeff
  return(b)
}


#' Fitted Values from a Fitted Binary Regression Model
#'
#' Returns the fitted probabilities \eqn{\hat{\mu}_i = P(Y_i=1)} (same as
#' \code{predict(object, type = "response")}).
#'
#' @param object An object of class \code{fit}.
#' @param ... Unused.
#'
#' @return Numeric vector of fitted probabilities (same length as \code{object@Eta}).
#'
#' @export
fitted.fit <- function(object, ...) {
  return(predict.fit(object = object, type = "response"))
}


#' Log-Likelihood of a Fitted Binary Regression Model
#'
#' Returns the Bernoulli log-likelihood at the fitted coefficients. The
#' response is recovered from the fit as fitted values plus raw residuals.
#' Enables \code{AIC()}, \code{BIC()}, and \code{anova()} with \code{logLik}.
#'
#' @param object An object of class \code{fit}.
#' @param ... Unused.
#'
#' @return An object of class \code{logLik} with attributes \code{df} (number of
#'   parameters) and \code{nobs} (number of observations).
#'
#' @export
logLik.fit <- function(object, ...) {
  mu <- predict.fit(object = object, type = "response")
  y <- as.numeric(mu + object@Residuals)
  ll <- QBinReg(
    y = y,
    h = object@Eta,
    model = object@Model,
    df = object@Df$df
  )
  p <- nrow(object@Coefficients)
  n <- length(object@Eta)
  out <- structure(
    ll,
    df = p,
    nobs = n,
    class = "logLik"
  )
  return(out)
}


#' Deviance of a Fitted Binary Regression Model
#'
#' Returns the binomial deviance \eqn{-2(\ell_{\mathrm{sat}} - \ell(\hat{\beta}))},
#' where the saturated log-likelihood is zero. Equivalently \eqn{-2} times the
#' fitted log-likelihood.
#'
#' @param object An object of class \code{fit}.
#' @param ... Unused.
#'
#' @return Scalar deviance value.
#'
#' @export
deviance.fit <- function(object, ...) {
  mu <- predict.fit(object = object, type = "response")
  y <- as.numeric(mu + object@Residuals)
  ll <- QBinReg(
    y = y,
    h = object@Eta,
    model = object@Model,
    df = object@Df$df
  )
  return(-2 * ll)
}


#' Predict from a Fitted Binary Regression Model
#'
#' Returns either the linear predictor \eqn{\eta = x'\hat{\beta}} or the fitted
#' probability \eqn{\mu = g^{-1}(\eta)}. If \code{x} is omitted, uses the
#' linear predictor from the fit (fitted values). When \code{se.fit = TRUE},
#' standard errors for the linear predictor are returned; \code{x} must be
#' supplied to compute them.
#'
#' @param object An object of class \code{fit}.
#' @param ... Unused.
#' @param x Optional new model matrix; if \code{NULL}, fitted \code{eta} or
#'   \code{response} from the fit are returned.
#' @param type \code{"eta"} for linear predictor, \code{"response"} for fitted
#'   probabilities \eqn{P(Y=1)}.
#' @param se.fit If \code{TRUE}, return a list with \code{fit} and \code{se.fit}
#'   (standard errors of the linear predictor). Requires \code{x} to be supplied.
#'
#' @return If \code{se.fit = FALSE}, a numeric vector of predictions. If
#'   \code{se.fit = TRUE}, a list with elements \code{fit} (predictions) and
#'   \code{se.fit} (vector of standard errors).
#'
#' @export
predict.fit <- function(object, ..., x = NULL, type = "eta", se.fit = FALSE) {
  if (se.fit && is.null(x)) {
    stop("Supply x to obtain standard errors for the linear predictor.")
  }
  if (!is.null(x)) {
    h <- MMP(x, as.matrix(object@Coefficients$Point))
  } else {
    h <- object@Eta
  }
  if (type == "eta") {
    out <- h
  } else if (type == "response") {
    out <- ActBinReg(h = h, model = object@Model, df = object@Df$df)
  }
  if (se.fit) {
    v_inv <- vcov.fit(object = object, inv = TRUE)
    se_eta <- sqrt(rowSums((MMP(x, v_inv)) * x))
    return(list(fit = out, se.fit = as.numeric(se_eta)))
  }
  return(out)
}


#' Extract Residuals from a Fitted Binary Regression Model
#'
#' Returns raw residuals \eqn{y - \hat{\mu}}, Pearson residuals
#' \eqn{(y - \hat{\mu}) / \sqrt{\hat{\mu}(1-\hat{\mu})}}, or deviance residuals
#' \eqn{\mathrm{sign}(y - \hat{\mu}) \sqrt{d_i}}, where \eqn{d_i} is the
#' observation's contribution to the binomial deviance.
#'
#' @param object An object of class \code{fit}.
#' @param ... Unused.
#' @param type \code{"raw"} for \eqn{y - \hat{\mu}}; \code{"pearson"} for
#'   standardized (Pearson) residuals; \code{"deviance"} for deviance residuals.
#'
#' @return Numeric vector of residuals (same length as \code{object@Residuals}).
#'
#' @export
residuals.fit <- function(object, ..., type = "raw") {
  raw <- object@Residuals
  mu <- predict.fit(object = object, type = "response")
  if (type == "raw") {
    out <- raw
  } else if (type == "pearson") {
    out <- raw / sqrt(mu * (1 - mu))
  } else if (type == "deviance") {
    y <- as.numeric(mu + raw)
    mu_safe <- pmax(pmin(mu, 1 - 1e-10), 1e-10)
    contrib <- -2 * (y * log(mu_safe) + (1 - y) * log(1 - mu_safe))
    out <- sign(y - mu) * sqrt(contrib)
  } else {
    stop("Select type from among: raw, pearson, deviance.")
  }
  return(out)
}


#' Variance-Covariance Matrix for a Fitted Binary Regression Model
#'
#' Returns the observed information matrix \eqn{J} (negative Hessian at the MLE),
#' or its inverse \eqn{J^{-1}} (asymptotic covariance of \eqn{\hat{\beta}}) if
#' \code{inv = TRUE}.
#'
#' @param object An object of class \code{fit}.
#' @param ... Unused.
#' @param inv If \code{FALSE}, return the information matrix \eqn{J}. If
#'   \code{TRUE}, return \eqn{J^{-1}} (covariance matrix of the coefficients).
#'
#' @return Numeric matrix (square, with dimension equal to the number of coefficients).
#'
#' @export
vcov.fit <- function(object, ..., inv = FALSE) {
  j <- object@Information
  if (inv) {
    j <- MatInv(j)
  }
  return(j)
}
