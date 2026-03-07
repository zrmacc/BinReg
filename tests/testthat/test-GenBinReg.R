# Tests for GenBinReg (generate binary outcomes).

test_that("GenBinReg returns binary vector of correct length", {
  set.seed(1);
  n <- 100;
  p <- 3;
  X <- cbind(1, matrix(rnorm(n * (p - 1)), nrow = n));
  b <- rep(0, p);
  y <- GenBinReg(X, b, model = "logistic");
  expect_type(y, "double");
  expect_length(y, n);
  expect_true(all(y %in% c(0, 1)));
})

test_that("GenBinReg rejects invalid model", {
  X <- matrix(1, nrow = 10, ncol = 1);
  b <- 1;
  expect_error(GenBinReg(X, b, model = "invalid"), "Select model from among");
})

test_that("GenBinReg requires df for robit", {
  X <- matrix(1, nrow = 10, ncol = 1);
  b <- 1;
  expect_error(GenBinReg(X, b, model = "robit"), "specify degrees of freedom");
})

test_that("GenBinReg accepts logistic, probit, robit", {
  set.seed(1);
  X <- cbind(1, rnorm(50));
  b <- c(0.5, -0.5);
  expect_silent(GenBinReg(X, b, model = "logistic"));
  expect_silent(GenBinReg(X, b, model = "probit"));
  expect_silent(GenBinReg(X, b, model = "robit", df = 5));
})

test_that("GenBinReg checks b length matches X columns", {
  X <- cbind(1, rnorm(10));
  b <- c(1, 2, 3);
  expect_error(GenBinReg(X, b, model = "logistic"), "as many elements as columns");
})
