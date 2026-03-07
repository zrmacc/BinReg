# Tests for fit class methods (coef, predict, residuals, vcov, print).

test_that("coef.fit returns named vector", {
  set.seed(201);
  X <- cbind(1, rnorm(50));
  y <- GenBinReg(X, c(0.5, -0.3), model = "logistic");
  M <- FitBinReg(y, X, model = "logistic", report = FALSE);
  b <- coef(M);
  expect_named(b);
  expect_length(b, 2);
})

test_that("predict.fit type eta returns linear predictor", {
  set.seed(202);
  X <- cbind(1, rnorm(50));
  y <- GenBinReg(X, c(0.5, -0.3), model = "logistic");
  M <- FitBinReg(y, X, model = "logistic", report = FALSE);
  eta <- predict(M, type = "eta");
  expect_equal(eta, M@Eta);
})

test_that("predict.fit type response returns probabilities in (0,1)", {
  set.seed(203);
  X <- cbind(1, rnorm(50));
  y <- GenBinReg(X, c(0.5, -0.3), model = "logistic");
  M <- FitBinReg(y, X, model = "logistic", report = FALSE);
  pred <- predict(M, type = "response");
  expect_true(all(pred >= 0 & pred <= 1));
})

test_that("predict.fit with new X uses coefficient estimates", {
  set.seed(204);
  X <- cbind(1, rnorm(50));
  y <- GenBinReg(X, c(0.5, -0.3), model = "logistic");
  M <- FitBinReg(y, X, model = "logistic", report = FALSE);
  X_new <- cbind(1, c(0, 1));
  pred_new <- predict(M, x = X_new, type = "eta");
  expect_length(pred_new, 2);
})

test_that("residuals.fit raw equals slot Residuals", {
  set.seed(205);
  X <- cbind(1, rnorm(50));
  y <- GenBinReg(X, c(0.5, -0.3), model = "logistic");
  M <- FitBinReg(y, X, model = "logistic", report = FALSE);
  expect_equal(residuals(M, type = "raw"), M@Residuals);
})

test_that("residuals.fit pearson has correct length", {
  set.seed(206);
  X <- cbind(1, rnorm(50));
  y <- GenBinReg(X, c(0.5, -0.3), model = "logistic");
  M <- FitBinReg(y, X, model = "logistic", report = FALSE);
  r_pearson <- residuals(M, type = "pearson");
  expect_length(r_pearson, length(y));
})

test_that("vcov.fit returns matrix, inv=TRUE returns inverse", {
  set.seed(207);
  X <- cbind(1, rnorm(50));
  y <- GenBinReg(X, c(0.5, -0.3), model = "logistic");
  M <- FitBinReg(y, X, model = "logistic", report = FALSE);
  J <- vcov(M, inv = FALSE);
  Ji <- vcov(M, inv = TRUE);
  expect_equal(dim(J), c(2, 2));
  expect_equal(dim(Ji), c(2, 2));
  expect_equal(J %*% Ji, diag(2), tolerance = 1e-8);
})

test_that("print.fit runs without error and returns invisible NULL", {
  set.seed(208);
  X <- cbind(1, rnorm(20));
  y <- GenBinReg(X, c(0.5, -0.3), model = "logistic");
  M <- FitBinReg(y, X, model = "logistic", report = FALSE);
  out <- capture.output(print(M));
  expect_true(length(out) > 0);
  expect_match(paste(out, collapse = " "), "Fitted");
})
