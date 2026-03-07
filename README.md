
# BinReg: Binary Regression Models

Zachary R. McCaw <br> Updated: 2026-03-06

[![R-CMD-check](https://github.com/zrmacc/BinReg/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zrmacc/BinReg/actions/workflows/R-CMD-check.yaml)

## Package Vignette

## Contents

- [Introduction](#introduction)
- [Estimation procedure](#estimation-procedure)
- [Logistic](#logistic)
- [Probit](#probit)
- [Robit](#robit)

## Introduction

This package provides implementations of regression models for a binary
outcome. Throughout denote the outcome $y_{i}\in\{0,1\}$, the covariates
$x_{i}\in\mathbb{R}^{p}$, and the linear predictor
$\eta_{i} = x_{i}'\beta$.

## Estimation procedure

Parameters are estimated by **iteratively re-weighted least squares
(IRLS)**. For each of the models below, the conditional mean of $y_i$
given $x_i$ is $\mu_i = g^{-1}(\eta_i)$, where $g^{-1}$ is the inverse
link (the CDF of the latent distribution: logistic, normal, or $t$).
IRLS treats the MLE as the solution to a sequence of weighted
least-squares problems.

**Initialization.** Coefficients are initialized by ordinary least
squares regressing $(y_i - \text{offset}_i)$ on $x_i$.

**Update step.** At the current linear predictor
$\eta = X\beta + \text{offset}$, define:

- **Fitted values:** $\mu_i = g^{-1}(\eta_i)$.
- **Delta:**
  $\delta_i = \frac{\partial g^{-1}(\eta_i)}{\partial \eta_i}$
  (derivative of the inverse link).
- **Working response:**
  $u_i = (\eta_i - \text{offset}_i) + \frac{y_i - \mu_i}{\delta_i}$.
- **Weights:** $w_i$ are chosen so that the weighted normal equations
  correspond to the score of the Bernoulli likelihood. For logistic
  regression, $w_i = \delta_i^2 / (\mu_i(1-\mu_i))$ reduces to
  $\mu_i(1-\mu_i)$; for probit and robit, $w_i$ has a closed form in
  terms of $\delta_i$, $\mu_i$, and $1-\mu_i$.

The updated $\beta$ is then the weighted least-squares solution:
$\beta^{(new)} = (X'WX)^{-1} X'W u$, where
$W = \text{diag}(w_1,\ldots,w_n)$.

**Convergence.** Iteration continues until the increase in the
log-likelihood falls below a tolerance (default `1e-8`) or a maximum
iteration count is reached. The observed information at convergence is
$J = X'WX$ (evaluated at the final weights), and standard errors for
coefficients are obtained from $J^{-1}$.

All three models use a C++ IRLS implementation; the robit link uses the
central $t$ (Rmath).

## Logistic

### Model

In logistic regression, the latent variable $z_{i}$ follows a logistic
distribution with center $\eta_{i}$ and unit scale:

$$
z_{i}|x_{i} \sim \text{Logistic}\big(\eta_{i},1) \\
y_{i} = I[z_{i}>0]
$$

## Estimation

Below, data are simulated for $n=10^{3}$ subjects. The model matrix `x`
includes an intercept and four standard normal covariates. The function
`GenBinReg` is provided for simulating from binary regression models.
The function `FitBinReg` with `model = "logistic"` specifies a logistic
model. Fitting uses the package’s C++ IRLS implementation.

``` r
set.seed(101)
library(BinReg)

n <- 1e3
x <- cbind(1, matrix(rnorm(n * 4), nrow = n))
b <- c(1, -1, 2, -1, 0)
y <- GenBinReg(x, b, model = "logistic")
m <- FitBinReg(y, x, model = "logistic")
show(m)
```

    ## Fitted logistic Model
    ## Estimated Coefficients:
    ##   Coeff   Point     SE  lower  upper        p
    ## 1    x1  1.0200 0.1020  0.825  1.220 7.65e-24
    ## 2    x2 -1.0000 0.1060 -1.210 -0.794 3.28e-21
    ## 3    x3  2.0400 0.1390  1.760  2.310 2.26e-48
    ## 4    x4 -1.0800 0.1080 -1.300 -0.874 6.49e-24
    ## 5    x5  0.0755 0.0931 -0.107  0.258 4.17e-01

### Inference

Wald tests for individual coefficients are stored in `m@Coefficients`
and displayed using the `show` method. The function `ScoreBinReg`
performs score tests on subsets of the regression coefficients. The test
is specified using a logical vector `l` with as many elements as columns
in the model matrix `x`. An element of `l` is set to `TRUE` if the
regression coefficient for that column of `x` is fixed under $H_{0}$. An
element of `l` is set to `FALSE` if the regression coefficient for that
column requires estimation under $H_{0}$. At least one element of `l`
must be `TRUE` (i.e. a test must be specified) and at least one element
of `l` must be `FALSE` (i.e. a null model must be estimable).

Below, various hypotheses are tested on the example data. The first is
an overall test that the coefficients for all covariates, other than the
intercept, are zero. The null hypothesis is
$H_{0}:\beta_{1}=\beta_{2}=\beta_{3}=\beta_{4}=0$, which is false. The
second is an individual test that the coefficient for the fourth
covariate is zero. The null hypothesis is $H_{0}:\beta_{4}=0$, which is
true. The third is a joint test that the coefficient for the second
covariate is zero, and the coefficient for the fourth covariate is two.
The null hypothesis is $H_{0}:\beta_{2}=0,\beta_{4}=2$, which is false.
The fourth is a joint test that the coefficients for the first and third
covariates are equal to negative one. The null hypothesis is
$H_{0}:\beta_{1}=\beta_{3}=-1$, which is true. All models include an
intercept $\beta_{0}$, since in each case `l[1] = FALSE`.

``` r
cat("Test of b1=b2=b3=b4=0:\n")
ScoreBinReg(y, x, l = c(FALSE, TRUE, TRUE, TRUE, TRUE), model = "logistic", report = FALSE)
cat("\n")
cat("Test of b4=0:\n")
ScoreBinReg(y, x, l = c(FALSE, FALSE, FALSE, FALSE, TRUE), model = "logistic", report = FALSE)
cat("\n")
cat("Test of b2=0, b4=2:\n")
ScoreBinReg(y, x, l = c(FALSE, FALSE, TRUE, FALSE, TRUE), b_10 = c(0, 2), model = "logistic", report = FALSE)
cat("\n")
cat("Test of b1=b3=-1:\n")
ScoreBinReg(y, x, l = c(FALSE, TRUE, FALSE, TRUE, FALSE), b_10 = c(-1, -1), model = "logistic", report = FALSE)
cat("\n")
```

    ## Test of b1=b2=b3=b4=0:
    ##        Score           df            p 
    ## 4.271668e+02 4.000000e+00 3.745524e-91 
    ## 
    ## Test of b4=0:
    ##     Score        df         p 
    ## 0.6583181 1.0000000 0.4171544 
    ## 
    ## Test of b2=0, b4=2:
    ##    Score       df        p 
    ## 1665.101    2.000    0.000 
    ## 
    ## Test of b1=b3=-1:
    ##     Score        df         p 
    ## 0.6456440 2.0000000 0.7241027

## Probit

### Model

In probit regression, the latent variable $z_{i}$ follows a normal
distribution with center $\eta_{i}$ and unit scale:

$$
z_{i}|x_{i} \sim N\big(\eta_{i},1) \\
y_{i} = I[z_{i}>0]
$$

### Estimation

The function `FitBinReg` with `model = "probit"` specifies a probit
model. Fitting uses the package’s C++ IRLS implementation.

``` r
y <- GenBinReg(x, b, model = "probit")
m <- FitBinReg(y, x, model = "probit")
show(m)
```

    ## Fitted probit Model
    ## Estimated Coefficients:
    ##   Coeff   Point     SE  lower   upper        p
    ## 1    x1  1.1000 0.0888  0.929  1.2800 2.06e-35
    ## 2    x2 -1.0800 0.0913 -1.250 -0.8960 5.16e-32
    ## 3    x3  2.1800 0.1450  1.900  2.4700 1.58e-51
    ## 4    x4 -1.0500 0.0892 -1.220 -0.8720 9.40e-32
    ## 5    x5 -0.0456 0.0684 -0.180  0.0884 5.05e-01

### Inference

The same hypotheses considered previously are tested for the probit
model.

``` r
cat("Test of b1=b2=b3=b4=0:\n")
ScoreBinReg(y, x, l = c(FALSE, TRUE, TRUE, TRUE, TRUE), model = "probit", report = FALSE)
cat("\n")
cat("Test of b4=0:\n")
ScoreBinReg(y, x, l = c(FALSE, FALSE, FALSE, FALSE, TRUE), model = "probit", report = FALSE)
cat("\n")
cat("Test of b2=0, b4=2:\n")
ScoreBinReg(y, x, l = c(FALSE, FALSE, TRUE, FALSE, TRUE), b_10 = c(0, 2), model = "probit", report = FALSE)
cat("\n")
cat("Test of b1=b3=-1:\n")
ScoreBinReg(y, x, l = c(FALSE, TRUE, FALSE, TRUE, FALSE), b_10 = c(-1, -1), model = "probit", report = FALSE)
cat("\n")
```

    ## Test of b1=b2=b3=b4=0:
    ##         Score            df             p 
    ##  5.399379e+02  4.000000e+00 1.537766e-115 
    ## 
    ## Test of b4=0:
    ## Score    df     p 
    ##     0     1     1 
    ## 
    ## Test of b2=0, b4=2:
    ##    Score       df        p 
    ## 14293.39     2.00     0.00 
    ## 
    ## Test of b1=b3=-1:
    ## Score    df     p 
    ##     0     2     1

## Robit

### Model

In robit regression, the latent variable $z_{i}$ follows a $t_{\nu}$
distribution with center $\eta_{i}$, unit scale, and specified degrees
of freedom $\nu$:

$$
z_{i}|x_{i} \sim t_{\nu}(\eta_{i}) \\
y_{i} = I[z_{i}>0]
$$

### Estimation

The function `FitBinReg` with `model = "robit"` specifies a robit model.
The degrees of freedom must be specified. The robit model with `df = 7`
is similar to the logistic model. Fitting uses the package’s C++ IRLS
implementation (central $t$ link via Rmath).

``` r
df <- 7
y <- GenBinReg(x, b, model = "robit", df = df)
m <- FitBinReg(y, x, model = "robit", df = df)
show(m)
```

    ## Fitted robit Model with 7 degrees of freedom
    ## Estimated Coefficients:
    ##   Coeff   Point     SE   lower  upper        p
    ## 1    x1  1.1900 0.1050  0.9860  1.400 6.32e-30
    ## 2    x2 -1.2400 0.1100 -1.4500 -1.020 3.62e-29
    ## 3    x3  2.3500 0.1720  2.0100  2.690 1.40e-42
    ## 4    x4 -1.1900 0.1060 -1.4000 -0.986 2.72e-29
    ## 5    x5  0.0816 0.0776 -0.0705  0.234 2.93e-01

### Inference

The same hypotheses considered previously are tested for the robit
model. Note that the degrees of freedom requires specification.

``` r
cat("Test of b1=b2=b3=b4=0:\n")
ScoreBinReg(y, x, l = c(FALSE, TRUE, TRUE, TRUE, TRUE), model = "robit", df = df, report = FALSE)
cat("\n")
cat("Test of b4=0:\n")
ScoreBinReg(y, x, l = c(FALSE, FALSE, FALSE, FALSE, TRUE), model = "robit", df = df, report = FALSE)
cat("\n")
cat("Test of b2=0, b4=2:\n")
ScoreBinReg(y, x, l = c(FALSE, FALSE, TRUE, FALSE, TRUE), b_10 = c(0, 2), model = "robit", df = df, report = FALSE)
cat("\n")
cat("Test of b1=b3=-1:\n")
ScoreBinReg(y, x, l = c(FALSE, TRUE, FALSE, TRUE, FALSE), b_10 = c(-1, -1), model = "robit", df = df, report = FALSE)
cat("\n")
```

    ## Test of b1=b2=b3=b4=0:
    ##         Score            df             p 
    ##  5.390587e+02  4.000000e+00 2.382911e-115 
    ## 
    ## Test of b4=0:
    ##     Score        df         p 
    ## 1.1064617 1.0000000 0.2928524 
    ## 
    ## Test of b2=0, b4=2:
    ##    Score       df        p 
    ## 3598.797    2.000    0.000 
    ## 
    ## Test of b1=b3=-1:
    ##      Score         df          p 
    ## 5.52201878 2.00000000 0.06322791
