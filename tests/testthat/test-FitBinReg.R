# Tests for FitBinReg (fitting binary regression).

test_that("FitBinReg returns fit object with expected slots", {
  set.seed(101);
  n <- 200;
  X <- cbind(1, matrix(rnorm(n * 2), nrow = n));
  b <- c(0.5, -0.5, 0.3);
  y <- GenBinReg(X, b, model = "logistic");
  M <- FitBinReg(y, X, model = "logistic", report = FALSE);
  expect_s4_class(M, "fit");
  expect_identical(M@Model, "logistic");
  expect_true(is.data.frame(M@Coefficients));
  expect_true(all(c("Coeff", "Point", "SE", "lower", "upper", "p") %in% names(M@Coefficients)));
  expect_length(M@Eta, n);
  expect_length(M@Residuals, n);
})

test_that("FitBinReg logistic recovers true coefficients approximately", {
  set.seed(102);
  n <- 2000;
  X <- cbind(1, matrix(rnorm(n * 2), nrow = n));
  b_true <- c(0.5, -0.5, 0.3);
  y <- GenBinReg(X, b_true, model = "logistic");
  M <- FitBinReg(y, X, model = "logistic", report = FALSE);
  b_est <- coef(M);
  expect_equal(as.numeric(b_est), b_true, tolerance = 0.15);
})

test_that("FitBinReg works with x = NULL (intercept only)", {
  set.seed(103);
  y <- rbinom(50, 1, 0.6);
  M <- FitBinReg(y, x = NULL, model = "logistic", report = FALSE);
  expect_s4_class(M, "fit");
  expect_equal(nrow(M@Coefficients), 1);
})

test_that("FitBinReg rejects invalid model", {
  y <- rep(0:1, 25);
  X <- cbind(1, rnorm(50));
  expect_error(FitBinReg(y, X, model = "invalid"), "Select model from among");
})

test_that("FitBinReg probit runs without error", {
  set.seed(104);
  n <- 100;
  X <- cbind(1, rnorm(n));
  b <- c(0, 0.5);
  y <- GenBinReg(X, b, model = "probit");
  M <- FitBinReg(y, X, model = "probit", report = FALSE);
  expect_s4_class(M, "fit");
  expect_identical(M@Model, "probit");
})

test_that("FitBinReg robit runs with df", {
  set.seed(105);
  n <- 100;
  X <- cbind(1, rnorm(n));
  b <- c(0, 0.5);
  y <- GenBinReg(X, b, model = "robit", df = 7);
  M <- FitBinReg(y, X, model = "robit", df = 7, report = FALSE);
  expect_s4_class(M, "fit");
  expect_identical(M@Model, "robit");
  expect_equal(M@Df$df, 7);
})
