test_that("score perturbations are invariant to adding the intercept", {
  y <- rep(c(0, 0, 1, 1, 0, 1), 10)
  score <- function(z) ScoreBinReg(y, cbind(1, z), c(FALSE, TRUE),
    method = "perturbation", seed = 55, n_perturb = 199)
  x <- rep(1:6, 10)
  expect_equal(score(x), score(x + 10), tolerance = 1e-8)
  expect_equal(WeightBinReg(9, "probit"), WeightBinReg(-9, "probit"), scale = 1e-17)
  expect_error(FitBinReg(c(1, 2, 0)), "binary")
})
