// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

//' Ordinary least squares.
//'
//' Fits \eqn{y = X\beta + \epsilon} with \eqn{\epsilon} iid; returns \eqn{\hat{\beta}},
//' residual variance estimate, information matrix, and residuals. Used for IRLS
//' starting values and null fits.
//'
//' @param y Response vector (length n).
//' @param X Design matrix (n x p).
//'
//' @return List: \code{Beta} (p x 1), \code{V} (scalar variance), \code{Ibb} (p x p),
//'   \code{Resid} (length n).
// [[Rcpp::export]]
SEXP FitOLS(const arma::vec& y, const arma::mat& X) {
  const int n = static_cast<int>(y.n_elem);
  const int p = static_cast<int>(X.n_cols);
  const arma::mat A = X.t() * X;
  const arma::vec b = arma::solve(A, X.t() * y);
  const arma::vec eps = y - X * b;
  const double qf = arma::dot(eps, eps);
  const double v = qf / (n - p);
  const arma::mat Ibb = A / v;
  return Rcpp::List::create(
      Rcpp::Named("Beta") = b,
      Rcpp::Named("V") = v,
      Rcpp::Named("Ibb") = Ibb,
      Rcpp::Named("Resid") = eps);
}

//' Weighted least squares.
//'
//' Fits \eqn{y_i = x_i'\beta + \epsilon_i} with \eqn{\epsilon_i} having variance
//' \eqn{\sigma^2/w_i}. Used at each IRLS step to update \eqn{\beta}. Returns
//' \eqn{\hat{\beta}}, weighted residual variance, information matrix, and residuals.
//'
//' @param y Response vector (length n).
//' @param X Design matrix (n x p).
//' @param w Weight vector (length n, positive).
//'
//' @return List: \code{Beta} (p x 1), \code{V} (scalar), \code{Ibb} (p x p),
//'   \code{Resid} (length n).
// [[Rcpp::export]]
SEXP FitWLS(const arma::vec& y, const arma::mat& X, const arma::vec& w) {
  const int n = static_cast<int>(y.n_elem);
  const int p = static_cast<int>(X.n_cols);
  const arma::mat A = X.t() * (X.each_col() % w);
  const arma::vec u = X.t() * (w % y);
  const arma::vec b = arma::solve(A, u);
  const arma::vec eps = y - X * b;
  const double qf = arma::dot(w % eps, eps);
  const double v = qf / (n - p);
  const arma::mat Ibb = A / v;
  return Rcpp::List::create(
      Rcpp::Named("Beta") = b,
      Rcpp::Named("V") = v,
      Rcpp::Named("Ibb") = Ibb,
      Rcpp::Named("Resid") = eps);
}
