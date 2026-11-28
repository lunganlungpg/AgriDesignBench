% Generated cleanly by scripts/generate_rd.R
\name{compute_reduced_info_matrix}
\alias{compute_reduced_info_matrix}
\title{Compute Reduced Fixed-Effects Treatment Information Matrix}
\usage{
compute_reduced_info_matrix(X_trt, X_nuis = NULL, V_inv = NULL)
}
\arguments{
\item{X_trt}{Numeric \eqn{N \times t} treatment incidence matrix.}
\item{X_nuis}{Optional numeric \eqn{N \times p_0} nuisance/blocking design matrix (defaults to intercept column \eqn{\mathbf{1}_N}).}
\item{V_inv}{Optional \eqn{N \times N} positive definite precision matrix (identity matrix by default for OLS efficiency).}
}
\description{
Computes the symmetric positive semi-definite treatment information matrix
\deqn{C_{\mathrm{trt}} = X_\tau^T \left(I_N - X_0 (X_0^T X_0)^- X_0^T\right) X_\tau}
numerically via a QR decomposition of the nuisance/blocking matrix \eqn{X_0}.
}
\value{
A symmetric \eqn{t \times t} numeric matrix \eqn{C_{\mathrm{trt}}}.
}
\examples{
X_t <- model.matrix(~ factor(rep(1:3, each = 4)) - 1)
X_0 <- model.matrix(~ factor(rep(1:4, times = 3)))
compute_reduced_info_matrix(X_t, X_0)
}
