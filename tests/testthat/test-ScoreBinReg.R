# Tests for ScoreBinReg (score test).

test_that("ScoreBinReg returns named vector with Score, df, p", {
  set.seed(301);
  n <- 200;
  X <- cbind(1, matrix(rnorm(n * 2), nrow = n));
  b <- c(0.5, -0.3, 0.2);
  y <- GenBinReg(X, b, model = "logistic");
  out <- ScoreBinReg(y, X, l = c(FALSE, FALSE, TRUE), model = "logistic", report = FALSE);
  expect_named(out, c("Score", "df", "p"));
  expect_gte(as.numeric(out["Score"]), 0);
  expect_equal(as.numeric(out["df"]), 1);
  expect_gte(as.numeric(out["p"]), 0);
  expect_lte(as.numeric(out["p"]), 1);
})

test_that("ScoreBinReg rejects L with wrong length", {
  set.seed(302);
  X <- cbind(1, rnorm(50), rnorm(50));
  y <- GenBinReg(X, c(0.5, -0.3, 0.1), model = "logistic");
  expect_error(
    ScoreBinReg(y, X, l = c(TRUE, FALSE), model = "logistic", report = FALSE),
    "as many entries as columns"
  );
})

test_that("ScoreBinReg requires at least one TRUE and one FALSE in L", {
  set.seed(303);
  X <- cbind(1, rnorm(50));
  y <- GenBinReg(X, c(0.5, -0.3), model = "logistic");
  expect_error(
    ScoreBinReg(y, X, l = c(FALSE, FALSE), model = "logistic", report = FALSE),
    "At least 1 entry of l should be TRUE"
  );
  expect_error(
    ScoreBinReg(y, X, l = c(TRUE, TRUE), model = "logistic", report = FALSE),
    "At least 1 entry of l should be FALSE"
  );
})

test_that("ScoreBinReg works for probit and robit", {
  set.seed(304);
  n <- 150;
  X <- cbind(1, matrix(rnorm(n * 2), nrow = n));
  b <- c(0.5, -0.3, 0.2);
  y_probit <- GenBinReg(X, b, model = "probit");
  y_robit <- GenBinReg(X, b, model = "robit", df = 7);
  L <- c(FALSE, FALSE, TRUE);
  expect_silent(ScoreBinReg(y_probit, X, L, model = "probit", report = FALSE));
  expect_silent(ScoreBinReg(y_robit, X, L, model = "robit", df = 7, report = FALSE));
})
