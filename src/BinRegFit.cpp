// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <Rcpp/Rmath.h>
#include <cmath>

namespace {

// Map model name to integer: 0 = logistic, 1 = probit, 2 = robit.
int model_index(const std::string& model) {
  if (model == "logistic") return 0;
  if (model == "probit") return 1;
  if (model == "robit") return 2;
  return -1;
}

// Inverse link (fitted probability P(Y=1 | eta)) for logistic, probit, or robit.
arma::vec act_vec(const arma::vec& eta, int model, double df) {
  arma::vec out(eta.n_elem);
  for (arma::uword i = 0; i < eta.n_elem; ++i) {
    double h = eta(i);
    if (model == 0) out(i) = R::plogis(h, 0.0, 1.0, 1, 0);
    else if (model == 1) out(i) = R::pnorm(h, 0.0, 1.0, 1, 0);
    else out(i) = R::pt(h, df, 1, 0);
  }
  return out;
}

// Derivative of the inverse link (d mu / d eta) for IRLS working weights.
arma::vec delta_vec(const arma::vec& eta, int model, double df) {
  arma::vec out(eta.n_elem);
  for (arma::uword i = 0; i < eta.n_elem; ++i) {
    double h = eta(i);
    if (model == 0) out(i) = R::dlogis(h, 0.0, 1.0, 0);
    else if (model == 1) out(i) = R::dnorm(h, 0.0, 1.0, 0);
    else out(i) = R::dt(h, df, 0);
  }
  return out;
}

// IRLS weight: delta^2 / (mu * (1 - mu)) for logistic; closed form for probit and robit.
arma::vec weight_vec(const arma::vec& eta, int model, double df) {
  arma::vec out(eta.n_elem);
  for (arma::uword i = 0; i < eta.n_elem; ++i) {
    double h = eta(i);
    if (model == 0) {
      out(i) = R::dlogis(h, 0.0, 1.0, 0);
    } else if (model == 1) {
      double d = R::dnorm(h, 0.0, 1.0, 0);
      double p = R::pnorm(h, 0.0, 1.0, 1, 0);
      double pn = R::pnorm(-h, 0.0, 1.0, 1, 0);
      out(i) = (d * d) / (p * pn);
    } else {
      double d = R::dt(h, df, 0);
      double p = R::pt(h, df, 1, 0);
      double pn = R::pt(-h, df, 1, 0);
      out(i) = (d * d) / (p * pn);
    }
  }
  return out;
}

// Bernoulli log-likelihood (used to check IRLS convergence).
double loglik(const arma::vec& y, const arma::vec& eta, int model, double df) {
  double out = 0.0;
  for (arma::uword i = 0; i < y.n_elem; ++i) {
    double h = eta(i);
    if (y(i) > 0.5) {
      if (model == 0) out += R::plogis(h, 0.0, 1.0, 1, 1);
      else if (model == 1) out += R::pnorm(h, 0.0, 1.0, 1, 1);
      else out += R::pt(h, df, 1, 1);
    } else {
      if (model == 0) out += R::plogis(h, 0.0, 1.0, 0, 1);
      else if (model == 1) out += R::pnorm(h, 0.0, 1.0, 0, 1);
      else out += R::pt(h, df, 0, 1);
    }
  }
  return out;
}

}  // End anonymous namespace.

//' Fit binary regression via IRLS (C++ implementation).
//'
//' Runs the full IRLS loop for logistic, probit, or robit; used internally by FitBinReg.
//' Iteration stops when the increase in log-likelihood is below \code{eps} or
//' \code{maxit} is reached. Offset may be scalar or a vector of length n.
//'
//' @param y Outcome vector (0/1).
//' @param x Model matrix (include intercept).
//' @param model Link name: "logistic", "probit", or "robit".
//' @param df Degrees of freedom for robit (ignored for logistic and probit).
//' @param offset Offset added to linear predictor (length 1 or n).
//' @param maxit Maximum IRLS iterations.
//' @param eps Convergence tolerance (minimum log-likelihood increase).
//' @return List with elements: \code{beta} (coefficient vector), \code{eta}
//'   (linear predictor), \code{information} (observed information matrix),
//'   \code{residuals} (raw y - mu).
// [[Rcpp::export]]
Rcpp::List FitBinRegIRLS(
    const arma::vec& y,
    const arma::mat& x,
    const std::string& model,
    double df,
    const arma::vec& offset,
    int maxit,
    double eps) {
  int model_idx = model_index(model);
  if (model_idx < 0) Rcpp::stop("model must be logistic, probit, or robit.");
  if (model_idx == 2 && df <= 0) Rcpp::stop("robit requires df > 0.");

  const arma::uword n = y.n_elem;
  arma::vec o;
  if (offset.n_elem == 1) {
    o = arma::vec(n, arma::fill::value(offset(0)));
  } else if (offset.n_elem == n) {
    o = offset;
  } else {
    Rcpp::stop("offset must have length 1 or n.");
  }

  // Initialize beta by OLS on (y - offset).
  arma::vec beta = arma::solve(x.t() * x, x.t() * (y - o));

  arma::vec eta = x * beta + o;
  double q_prev = loglik(y, eta, model_idx, df);

  for (int it = 0; it < maxit; ++it) {
    arma::vec w = weight_vec(eta, model_idx, df);
    arma::vec mu = act_vec(eta, model_idx, df);
    // For the logit link the derivative equals the IRLS weight.
    arma::vec d;
    if (model_idx != 0) d = delta_vec(eta, model_idx, df);
    const arma::vec& derivative = model_idx == 0 ? w : d;
    arma::vec u = (eta - o) + (y - mu) / derivative;

    arma::mat A = x.t() * (x.each_col() % w);
    arma::vec rhs = x.t() * (w % u);
    beta = arma::solve(A, rhs);
    eta = x * beta + o;
    double q_curr = loglik(y, eta, model_idx, df);
    double inc = q_curr - q_prev;

    if (inc < eps) break;
    if (inc > 0) q_prev = q_curr;
  }

  arma::vec w_final = weight_vec(eta, model_idx, df);
  arma::mat information = x.t() * (x.each_col() % w_final);
  arma::vec mu_final = act_vec(eta, model_idx, df);
  arma::vec residuals = y - mu_final;

  return Rcpp::List::create(
      Rcpp::Named("beta") = beta,
      Rcpp::Named("eta") = eta,
      Rcpp::Named("information") = information,
      Rcpp::Named("residuals") = residuals);
}

//' Score statistic for binary regression (C++ implementation).
//'
//' Computes the score test statistic from null-fit residuals and IRLS
//' weights/deltas (supplied from R). Used by ScoreBinReg. Implements the
//' quadratic form in the score and the efficient information (Schur complement).
//'
//' @param x_a Design columns with fixed coefficients under the null (alternative subset).
//' @param x_b Design columns estimated under the null.
//' @param res_null Raw residuals (y - mu) from the null fit.
//' @param w IRLS weights at the null fit (e.g. from WeightBinReg).
//' @param d Inverse-link derivative at the null fit (e.g. from DeltaBinReg).
//' @param info_null Observed information matrix of the null fit.
//' @return Scalar score statistic (asymptotically chi-squared under the null).
// [[Rcpp::export]]
double ScoreStat(
    const arma::mat& x_a,
    const arma::mat& x_b,
    const arma::vec& res_null,
    const arma::vec& w,
    const arma::vec& d,
    const arma::mat& info_null) {
  arma::vec u = x_a.t() * (w % res_null / d);
  arma::mat i_bb = x_a.t() * (x_a.each_col() % w);
  arma::mat i_ba = x_a.t() * (x_b.each_col() % w);
  arma::mat v = i_bb - i_ba * arma::solve(info_null, i_ba.t());
  v = arma::symmatl(v);  // ensure exact symmetry for eig_sym
  const arma::uword k = v.n_rows;
  const double tol = 1e-10;
  double t_score;
  if (k == 1) {
    double v00 = v(0, 0);
    if (v00 > tol) {
      t_score = u(0) * u(0) / v00;
    } else {
      t_score = 0.0;
    }
  } else {
    arma::mat v_inv;
    arma::vec eigval;
    arma::mat eigvec;
    if (arma::eig_sym(eigval, eigvec, v)) {
      const double eig_tol = tol * std::max(1.0, arma::max(arma::abs(eigval)));
      arma::vec inv_eig(eigval.n_elem);
      for (arma::uword i = 0; i < eigval.n_elem; i++) {
        inv_eig(i) = (eigval(i) > eig_tol) ? (1.0 / eigval(i)) : 0.0;
      }
      v_inv = eigvec * arma::diagmat(inv_eig) * eigvec.t();
      t_score = arma::as_scalar(u.t() * v_inv * u);
    } else {
      try {
        double lam = tol * std::max(1.0, arma::norm(v, "fro"));
        arma::mat v_ridge = v + lam * arma::eye(k, k);
        v_inv = arma::inv(v_ridge);
        t_score = arma::as_scalar(u.t() * v_inv * u);
      } catch (const std::exception&) {
        t_score = 0.0;
      }
      if (!std::isfinite(t_score)) {
        t_score = 0.0;
      }
    }
  }
  return t_score;
}

//' Score statistic and inverse efficient information for binary regression.
//'
//' Same as \code{ScoreStat} but also returns \code{v_inv} for perturbation p-values.
//' \code{scaled_contrib} should be \code{w * res_null / d} (observation-wise score contribution).
//'
//' @param x_a Design columns for tested coefficients (alternative subset).
//' @param x_b Design columns estimated under the null.
//' @param res_null Raw residuals from the null fit.
//' @param w IRLS weights at the null fit.
//' @param d Delta at the null fit.
//' @param info_null Observed information matrix of the null fit.
//' @return List with elements \code{ts} (scalar) and \code{v_inv} (k x k matrix).
// [[Rcpp::export]]
Rcpp::List ScoreStatWithInfo(
    const arma::mat& x_a,
    const arma::mat& x_b,
    const arma::vec& res_null,
    const arma::vec& w,
    const arma::vec& d,
    const arma::mat& info_null) {
  arma::vec scaled_contrib = w % res_null / d;
  arma::vec u = x_a.t() * scaled_contrib;
  arma::mat i_bb = x_a.t() * (x_a.each_col() % w);
  arma::mat i_ba = x_a.t() * (x_b.each_col() % w);
  arma::mat v = i_bb - i_ba * arma::solve(info_null, i_ba.t());
  v = arma::symmatl(v);  // ensure exact symmetry for eig_sym
  const arma::uword k = v.n_rows;
  const double tol = 1e-10;
  arma::mat v_inv;
  double ts;
  if (k == 1) {
    double v00 = v(0, 0);
    if (v00 > tol) {
      v_inv = arma::mat(1, 1);
      v_inv(0, 0) = 1.0 / v00;
      ts = u(0) * u(0) / v00;
    } else {
      v_inv = arma::zeros(1, 1);
      ts = 0.0;
    }
  } else {
    arma::vec eigval;
    arma::mat eigvec;
    if (arma::eig_sym(eigval, eigvec, v)) {
      const double eig_tol = tol * std::max(1.0, arma::max(arma::abs(eigval)));
      arma::vec inv_eig(eigval.n_elem);
      for (arma::uword i = 0; i < eigval.n_elem; i++) {
        inv_eig(i) = (eigval(i) > eig_tol) ? (1.0 / eigval(i)) : 0.0;
      }
      v_inv = eigvec * arma::diagmat(inv_eig) * eigvec.t();
      ts = arma::as_scalar(u.t() * v_inv * u);
    } else {
      try {
        double lam = tol * std::max(1.0, arma::norm(v, "fro"));
        arma::mat v_ridge = v + lam * arma::eye(k, k);
        v_inv = arma::inv(v_ridge);
        ts = arma::as_scalar(u.t() * v_inv * u);
      } catch (const std::exception&) {
        v_inv = arma::eye(k, k);
        ts = 0.0;
      }
      if (!std::isfinite(ts)) {
        v_inv = arma::eye(k, k);
        ts = 0.0;
      }
    }
  }
  return Rcpp::List::create(
      Rcpp::Named("ts") = ts,
      Rcpp::Named("v_inv") = v_inv);
}

//' Perturbation-based score statistics for binary regression.
//'
//' For each column of \code{weights}, computes the score statistic using the
//' perturbed score \eqn{U_b = X_a' (w \odot \zeta)}, where \eqn{\zeta} is
//' \code{scaled_contrib} (observation-wise contribution to the score).
//'
//' @param x_a Design matrix for tested coefficients (n x k).
//' @param scaled_contrib Vector of length n: \code{w * res_null / d}.
//' @param v_inv Inverse of the efficient information matrix (k x k).
//' @param weights Matrix of Rademacher weights (n x n_perturb); each column is one perturbation.
//' @return Vector of length n_perturb containing the perturbed test statistics.
// [[Rcpp::export]]
arma::vec ScorePerturbationBinReg(
    const arma::mat& x_a,
    const arma::vec& scaled_contrib,
    const arma::mat& v_inv,
    const arma::mat& weights) {
  const int n_perturb = static_cast<int>(weights.n_cols);
  arma::vec perturb_stats(n_perturb);
  for (int i = 0; i < n_perturb; i++) {
    arma::vec u_b = x_a.t() * (weights.col(i) % scaled_contrib);
    perturb_stats(i) = arma::as_scalar(u_b.t() * v_inv * u_b);
  }
  return perturb_stats;
}
