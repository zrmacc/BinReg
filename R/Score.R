# Purpose: Score test for binary regression models.
# Updated: 2026-03-06.

#' Rademacher perturbation weight matrix
#'
#' Used for perturbation-based score test p-values. Each column is one
#' Rademacher vector (entries in \{-1, 1\}).
#'
#' @param n_obs Number of observations (rows).
#' @param n_perturb Number of perturbation vectors (columns).
#'
#' @return Matrix of size n_obs x n_perturb with entries in \{-1, 1\}.
#'
#' @keywords internal
.RademacherWeights <- function(n_obs, n_perturb) {
  w <- 2 * stats::rbinom(n = n_obs * n_perturb, size = 1, prob = 0.5) - 1
  return(matrix(w, nrow = n_obs, ncol = n_perturb))
}

#' Perturbation-based p-value
#'
#' P-value is (1 + number of perturbed statistics >= observed) / (1 + n_perturb).
#'
#' @param perturb_stats Numeric vector of perturbed test statistics.
#' @param ts Observed test statistic (scalar).
#' @param n_perturb Total number of perturbations (including observed).
#'
#' @return Scalar p-value in (0, 1].
#'
#' @keywords internal
.PerturbationPValue <- function(perturb_stats, ts, n_perturb) {
  return((1 + sum(perturb_stats >= ts)) / (1 + n_perturb))
}

#' Input checks for ScoreBinReg
#'
#' Validates \code{y}, \code{x}, \code{l}, \code{b_10}, \code{model}, and \code{df}.
#' Ensures \code{l} has one entry per column of \code{x}, at least one \code{TRUE}
#' and one \code{FALSE}, no missing values in \code{y} or \code{x}, and \code{b_10}
#' length matches \code{sum(l)} (defaults to zero when \code{b_10} is \code{NULL}).
#' Stops with an error if any check fails.
#'
#' @param y Outcome vector (must be numeric, no NA).
#' @param x Model matrix (must be numeric matrix, no NA).
#' @param l Logical vector (length \code{ncol(x)}); \code{TRUE} = fixed under null.
#' @param b_10 Null values for coefficients where \code{l} is \code{TRUE}; \code{NULL} replaced by zeros.
#' @param model Link name: \code{"logistic"}, \code{"probit"}, or \code{"robit"}.
#' @param df Degrees of freedom for robit (required when \code{model == "robit"}).
#'
#' @return The validated \code{b_10} (numeric vector of length \code{sum(l)}).
#'
#' @keywords internal
.InputCheckScoreBinReg <- function(y, x, l, b_10, model, df) {
  if (!is.vector(y)) {
    stop("A numeric vector is expected for y.")
  }
  if (!is.matrix(x)) {
    stop("A numeric matrix is expected for x.")
  }
  if (!is.logical(l)) {
    stop("A logical vector is expected for l.")
  }
  q <- ncol(x)
  k <- sum(l)
  if (length(l) != q) {
    stop("l should have as many entries as columns in x.")
  }
  if (k == 0) {
    stop("At least 1 entry of l should be TRUE.")
  }
  if (k == q) {
    stop("At least 1 entry of l should be FALSE.")
  }
  n_miss <- sum(is.na(y)) + sum(is.na(x))
  if (n_miss > 0) {
    stop("Neither y nor x should contain missing values.")
  }
  if (is.null(b_10)) {
    b_10 <- rep(0, times = k)
  }
  if (length(b_10) != k) {
    stop("b_10 should contain a reference value for each TRUE element of l.")
  }
  .ValidateModelDF(model = model, df = df)
  return(b_10)
}

#' Score Test for Binary Regression
#'
#' Tests the hypothesis that a subset of the regression coefficients equal
#' specified values. Partition \eqn{\beta = (\beta_1, \beta_2)}. The null is
#' \eqn{H_0: \beta_1 = \beta_{10}}. The logical vector \code{l} has one entry per
#' column of \code{x}: \code{TRUE} for coefficients fixed under \eqn{H_0}
#' (\eqn{\beta_1}), \code{FALSE} for those estimated under \eqn{H_0} (\eqn{\beta_2}).
#' At least one \code{TRUE} and one \code{FALSE} are required. The test statistic
#' is asymptotically \eqn{\chi^2} with degrees of freedom equal to the number of
#' \code{TRUE} entries.
#'
#' @param y Binary outcome vector (0/1).
#' @param x Numeric model matrix (same as used for the full model).
#' @param l Logical vector of length \code{ncol(x)}: \code{TRUE} for coefficients
#'   fixed under the null, \code{FALSE} for coefficients estimated under the null.
#' @param b_10 Numeric vector of null values for the coefficients where \code{l}
#'   is \code{TRUE}. Length must equal \code{sum(l)}. Defaults to zero for each.
#' @param model Link name: \code{"logistic"}, \code{"probit"}, or \code{"robit"}.
#' @param df Degrees of freedom for the robit model (required when \code{model == "robit"}).
#' @param method \code{"asymptotic"} for chi-squared p-value; \code{"perturbation"} for
#'   perturbation-based p-value (Rademacher weights on nuisance-adjusted scores).
#' @param n_perturb Number of perturbation replicates when \code{method = "perturbation"}.
#' @param seed Optional seed for the RNG when \code{method = "perturbation"} (passed to
#'   \code{set.seed}); use for reproducible perturbation p-values.
#' @param sig Significance level for the null fit's confidence intervals (passed to \code{FitBinReg}).
#' @param eps Convergence tolerance for the null fit IRLS (passed to \code{FitBinReg}).
#' @param maxit Maximum IRLS iterations for the null fit (passed to \code{FitBinReg}).
#' @param report Whether to report progress from the null fit (passed to \code{FitBinReg}).
#'
#' @return A named numeric vector with elements \code{Score} (chi-squared statistic),
#'   \code{df} (degrees of freedom), and \code{p} (p-value).
#'
#' @importFrom stats predict resid
#'
#' @export
#'
#' @examples
#' \dontrun{
#' set.seed(101)
#' x <- cbind(1, matrix(stats::rnorm(n = 4 * 1e3), nrow = 1e3))
#' b <- c(1, -1, 2, -1, 0)
#' y <- GenBinReg(x, b, model = "logistic")
#' ScoreBinReg(y = y, x = x, l = c(FALSE, TRUE, TRUE, TRUE, TRUE),
#'     model = "logistic", report = FALSE)
#' ScoreBinReg(y = y, x = x, l = c(FALSE, FALSE, FALSE, FALSE, TRUE),
#'     model = "logistic", report = FALSE)
#' ScoreBinReg(y = y, x = x, l = c(FALSE, FALSE, TRUE, FALSE, TRUE), b_10 = c(0, 2),
#'     model = "logistic", report = FALSE)
#' ScoreBinReg(y = y, x = x, l = c(FALSE, TRUE, FALSE, TRUE, FALSE), b_10 = c(-1, -1),
#'     model = "logistic", report = FALSE)
#' }
ScoreBinReg <- function(
    y,
    x,
    l,
    b_10 = NULL,
    model = "logistic",
    df = NULL,
    method = "asymptotic",
    n_perturb = 1e3,
    seed = NULL,
    sig = 0.05,
    eps = 1e-8,
    maxit = 10,
    report = TRUE
) {
  method_choices <- c("asymptotic", "perturbation")
  if (!(method %in% method_choices)) {
    stop("Select method from among: asymptotic, perturbation.")
  }
  b_10 <- .InputCheckScoreBinReg(y = y, x = x, l = l, b_10 = b_10, model = model, df = df)
  k <- sum(l)

  # Partition design matrix, fit null model, then compute score statistic and p-value.
  x_a <- x[, l, drop = FALSE]
  x_b <- x[, !l, drop = FALSE]
  m_0 <- FitBinReg(
    y = y,
    x = x_b,
    model = model,
    offset = MMP(x_a, as.matrix(b_10)),
    df = df,
    sig = sig,
    eps = eps,
    maxit = maxit,
    report = report
  )
  e_0 <- as.numeric(resid(m_0, type = "raw"))
  h_0 <- as.numeric(predict(m_0, type = "eta"))
  w_0 <- as.numeric(WeightBinReg(h = h_0, model = model, df = df))
  d_0 <- as.numeric(DeltaBinReg(h = h_0, model = model, df = df))

  if (method == "asymptotic") {
    t_score <- ScoreStat(
      x_a = x_a,
      x_b = x_b,
      res_null = e_0,
      w = w_0,
      d = d_0,
      info_null = m_0@Information
    )
    p_val <- stats::pchisq(q = t_score, df = k, lower.tail = FALSE)
  } else {
    if (!is.null(seed)) {
      set.seed(seed)
    }
    score_out <- ScoreStatWithInfo(
      x_a = x_a,
      x_b = x_b,
      res_null = e_0,
      w = w_0,
      d = d_0,
      info_null = m_0@Information
    )
    t_score <- as.numeric(score_out$ts)
    scaled_contrib <- as.numeric(w_0 * e_0 / d_0)
    weights <- .RademacherWeights(n_obs = length(y), n_perturb = n_perturb)
    # The null fit estimates nuisance coefficients. Apply multipliers
    # to the efficient score, projecting out the nuisance design first.
    projection <- solve(m_0@Information, crossprod(x_b, w_0 * x_a))
    perturb_stats <- ScorePerturbationBinReg(
      x_a = x_a - x_b %*% projection,
      scaled_contrib = scaled_contrib,
      v_inv = score_out$v_inv,
      weights = weights
    )
    p_val <- .PerturbationPValue(
      perturb_stats = as.numeric(perturb_stats),
      ts = t_score,
      n_perturb = n_perturb
    )
  }
  out <- c(t_score, k, p_val)
  names(out) <- c("Score", "df", "p")
  return(out)
}
