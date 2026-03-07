// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

//' Matrix determinant.
//'
//' Calculates the determinant of \eqn{A}.
//'
//' @param A Numeric matrix.
//' @return Scalar.
// [[Rcpp::export]]
SEXP Det(const arma::mat& A) {
  const double d = arma::det(A);
  return Rcpp::wrap(d);
}

//' Matrix inner product.
//'
//' Calculates the cross-product \eqn{A'B} (transpose of first argument times second).
//'
//' @param A Numeric matrix (left factor, transposed).
//' @param B Numeric matrix (right factor).
//' @return Numeric matrix of dimension \code{ncol(A)} by \code{ncol(B)}.
// [[Rcpp::export]]
SEXP MatIP(const arma::mat& A, const arma::mat& B) {
  const arma::mat AtB = A.t() * B;
  return Rcpp::wrap(AtB);
}

//' Matrix inverse.
//'
//' Calculates the Moore-Penrose pseudo-inverse \eqn{A^{+}} (via \code{arma::pinv}),
//' so that singular or non-square matrices are handled.
//'
//' @param A Numeric matrix.
//' @return Numeric matrix (pseudo-inverse).
// [[Rcpp::export]]
SEXP MatInv(const arma::mat& A) {
  const arma::mat Ai = arma::pinv(A);
  return Rcpp::wrap(Ai);
}

//' Matrix-matrix product.
//'
//' Calculates the product \eqn{AB}.
//'
//' @param A Numeric matrix.
//' @param B Numeric matrix.
//' @return Numeric matrix.
// [[Rcpp::export]]
SEXP MMP(const arma::mat& A, const arma::mat& B) {
  const arma::mat C = A * B;
  return Rcpp::wrap(C);
}

//' Quadratic form.
//'
//' Calculates the quadratic form \eqn{X'AX}.
//'
//' @param X Numeric matrix.
//' @param A Numeric matrix.
//' @return Numeric matrix.
// [[Rcpp::export]]
SEXP MatQF(const arma::mat& X, const arma::mat& A) {
  const arma::mat Q = X.t() * A * X;
  return Rcpp::wrap(Q);
}

//' Schur complement.
//'
//' Calculates the efficient information \eqn{I_{bb}-I_{ba}I_{aa}^{-1}I_{ab}}.
//'
//' @param Ibb Information of target parameter.
//' @param Iaa Information of nuisance parameter.
//' @param Iba Cross information between target and nuisance parameters.
//' @return Numeric matrix.
// [[Rcpp::export]]
SEXP SchurC(const arma::mat& Ibb, const arma::mat& Iaa, const arma::mat& Iba) {
  const arma::mat E = Ibb - Iba * arma::solve(Iaa, Iba.t());
  return Rcpp::wrap(E);
}

//' Matrix trace.
//'
//' Calculates the trace of a matrix \eqn{A}.
//'
//' @param A Numeric matrix.
//' @return Scalar.
// [[Rcpp::export]]
SEXP Tr(const arma::mat& A) {
  const double t = arma::trace(A);
  return Rcpp::wrap(t);
}
