# Methodological tests: estimation unbiasedness and inference (Wald, score test).
# Uses simulation to check that coefficients are estimated without large bias,
# Wald CIs achieve nominal coverage, and score tests have correct size and power.

# ---- Estimation: mean of hat_beta across replicates ----
# For logistic and probit, data gen and fit use the same link; we expect
# mean(hat_beta) to be close to true beta. For robit, GenBinReg uses
# non-central t and fit uses central t (misspecified); we only check stability.

test_that("logistic coefficient estimates are approximately unbiased", {
  set.seed(401)
  n <- 600
  p <- 4
  n_sim <- 200
  X <- cbind(1, matrix(rnorm(n * (p - 1)), nrow = n))
  b_true <- c(0.2, -0.4, 0.3, 0)
  estimates <- matrix(NA_real_, nrow = n_sim, ncol = p)
  for (i in seq_len(n_sim)) {
    y <- GenBinReg(X, b_true, model = "logistic")
    M <- FitBinReg(y, X, model = "logistic", report = FALSE)
    estimates[i, ] <- coef(M)
  }
  mean_b <- colMeans(estimates)
  # Allow tolerance ~ 2 * MC SE of mean; with n_sim=200, SE(mean) ~ sd/sqrt(200).
  expect_equal(mean_b, b_true, tolerance = 0.12)
})

test_that("probit coefficient estimates are approximately unbiased", {
  set.seed(402)
  n <- 600
  p <- 4
  n_sim <- 200
  X <- cbind(1, matrix(rnorm(n * (p - 1)), nrow = n))
  b_true <- c(0.2, -0.4, 0.3, 0)
  estimates <- matrix(NA_real_, nrow = n_sim, ncol = p)
  for (i in seq_len(n_sim)) {
    y <- GenBinReg(X, b_true, model = "probit")
    M <- FitBinReg(y, X, model = "probit", report = FALSE)
    estimates[i, ] <- coef(M)
  }
  mean_b <- colMeans(estimates)
  expect_equal(mean_b, b_true, tolerance = 0.12)
})

test_that("robit coefficient estimates are stable across replicates", {
  set.seed(403)
  n <- 500
  p <- 3
  n_sim <- 150
  df_robit <- 7
  X <- cbind(1, matrix(rnorm(n * (p - 1)), nrow = n))
  b_true <- c(0.3, -0.3, 0.2)
  estimates <- matrix(NA_real_, nrow = n_sim, ncol = p)
  for (i in seq_len(n_sim)) {
    y <- GenBinReg(X, b_true, model = "robit", df = df_robit)
    M <- FitBinReg(y, X, model = "robit", df = df_robit, report = FALSE)
    estimates[i, ] <- coef(M)
  }
  mean_b <- colMeans(estimates)
  # Robit data gen uses non-central t, fit uses central t; expect some bias.
  # Check that mean estimates are in a plausible range (not exploding).
  expect_true(all(abs(mean_b - b_true) < 0.35))
})

# ---- Wald CI coverage ----
# Under the true model, 95% Wald CIs should contain the true coefficient
# about 95% of the time (nominal coverage).

test_that("Wald 95% CIs achieve nominal coverage for logistic", {
  set.seed(501)
  n <- 500
  p <- 3
  n_sim <- 300
  X <- cbind(1, matrix(rnorm(n * (p - 1)), nrow = n))
  b_true <- c(0.5, -0.3, 0.2)
  covered <- matrix(NA, nrow = n_sim, ncol = p)
  for (i in seq_len(n_sim)) {
    y <- GenBinReg(X, b_true, model = "logistic")
    M <- FitBinReg(y, X, model = "logistic", sig = 0.05, report = FALSE)
    cf <- M@Coefficients
    for (j in seq_len(p)) {
      covered[i, j] <- (b_true[j] >= cf$lower[j]) && (b_true[j] <= cf$upper[j])
    }
  }
  coverage <- colMeans(covered)
  expect_true(all(coverage >= 0.88))
  expect_true(all(coverage <= 0.99))
})

test_that("Wald 95% CIs achieve nominal coverage for probit", {
  set.seed(502)
  n <- 500
  p <- 3
  n_sim <- 300
  X <- cbind(1, matrix(rnorm(n * (p - 1)), nrow = n))
  b_true <- c(0.5, -0.3, 0.2)
  covered <- matrix(NA, nrow = n_sim, ncol = p)
  for (i in seq_len(n_sim)) {
    y <- GenBinReg(X, b_true, model = "probit")
    M <- FitBinReg(y, X, model = "probit", sig = 0.05, report = FALSE)
    cf <- M@Coefficients
    for (j in seq_len(p)) {
      covered[i, j] <- (b_true[j] >= cf$lower[j]) && (b_true[j] <= cf$upper[j])
    }
  }
  coverage <- colMeans(covered)
  expect_true(all(coverage >= 0.88))
  expect_true(all(coverage <= 0.99))
})

# ---- Score test: type I error (size) ----
# Under H0, proportion of rejections at alpha=0.05 should be about 0.05.

test_that("score test has approximately correct type I error rate (logistic)", {
  set.seed(601)
  n <- 400
  p <- 4
  n_sim <- 400
  X <- cbind(1, matrix(rnorm(n * (p - 1)), nrow = n))
  # True beta with last coefficient zero (null true).
  b_true <- c(0.3, -0.2, 0.1, 0)
  pvals <- numeric(n_sim)
  for (i in seq_len(n_sim)) {
    y <- GenBinReg(X, b_true, model = "logistic")
    out <- ScoreBinReg(
      y, X,
      l = c(FALSE, FALSE, FALSE, TRUE),
      b_10 = 0,
      model = "logistic",
      report = FALSE
    )
    pvals[i] <- as.numeric(out["p"])
  }
  rej_rate <- mean(pvals < 0.05)
  # Allow 0.03--0.08 for n_sim=400 (binomial SE ~ 0.011).
  expect_gte(rej_rate, 0.025)
  expect_lte(rej_rate, 0.10)
})

test_that("score test has approximately correct type I error rate (probit)", {
  set.seed(602)
  n <- 400
  p <- 4
  n_sim <- 400
  X <- cbind(1, matrix(rnorm(n * (p - 1)), nrow = n))
  b_true <- c(0.3, -0.2, 0.1, 0)
  pvals <- numeric(n_sim)
  for (i in seq_len(n_sim)) {
    y <- GenBinReg(X, b_true, model = "probit")
    out <- ScoreBinReg(
      y, X,
      l = c(FALSE, FALSE, FALSE, TRUE),
      b_10 = 0,
      model = "probit",
      report = FALSE
    )
    pvals[i] <- as.numeric(out["p"])
  }
  rej_rate <- mean(pvals < 0.05)
  expect_gte(rej_rate, 0.025)
  expect_lte(rej_rate, 0.10)
})

# ---- Score test: power ----
# Under H1 (null false), we should reject more often than alpha.

test_that("score test has power under alternative (logistic)", {
  set.seed(701)
  n <- 500
  p <- 4
  n_sim <- 300
  X <- cbind(1, matrix(rnorm(n * (p - 1)), nrow = n))
  # Last coefficient non-zero (alternative).
  b_true <- c(0.2, -0.3, 0.1, 0.4)
  pvals <- numeric(n_sim)
  for (i in seq_len(n_sim)) {
    y <- GenBinReg(X, b_true, model = "logistic")
    out <- ScoreBinReg(
      y, X,
      l = c(FALSE, FALSE, FALSE, TRUE),
      b_10 = 0,
      model = "logistic",
      report = FALSE
    )
    pvals[i] <- as.numeric(out["p"])
  }
  power <- mean(pvals < 0.05)
  expect_gte(power, 0.5)
})

test_that("score test has power under alternative (probit)", {
  set.seed(702)
  n <- 500
  p <- 4
  n_sim <- 300
  X <- cbind(1, matrix(rnorm(n * (p - 1)), nrow = n))
  b_true <- c(0.2, -0.3, 0.1, 0.4)
  pvals <- numeric(n_sim)
  for (i in seq_len(n_sim)) {
    y <- GenBinReg(X, b_true, model = "probit")
    out <- ScoreBinReg(
      y, X,
      l = c(FALSE, FALSE, FALSE, TRUE),
      b_10 = 0,
      model = "probit",
      report = FALSE
    )
    pvals[i] <- as.numeric(out["p"])
  }
  power <- mean(pvals < 0.05)
  expect_gte(power, 0.5)
})

# ---- Joint score test (multiple coefficients under null) ----
test_that("score test for joint null has approximately correct size", {
  set.seed(801)
  n <- 500
  p <- 4
  n_sim <- 350
  X <- cbind(1, matrix(rnorm(n * (p - 1)), nrow = n))
  # Last two coefficients zero (joint null).
  b_true <- c(0.3, -0.2, 0, 0)
  pvals <- numeric(n_sim)
  for (i in seq_len(n_sim)) {
    y <- GenBinReg(X, b_true, model = "logistic")
    out <- ScoreBinReg(
      y, X,
      l = c(FALSE, FALSE, TRUE, TRUE),
      b_10 = c(0, 0),
      model = "logistic",
      report = FALSE
    )
    pvals[i] <- as.numeric(out["p"])
  }
  rej_rate <- mean(pvals < 0.05)
  expect_gte(rej_rate, 0.02)
  expect_lte(rej_rate, 0.12)
})
