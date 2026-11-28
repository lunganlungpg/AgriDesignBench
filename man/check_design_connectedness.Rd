% Generated cleanly by scripts/generate_rd.R
\name{check_design_connectedness}
\alias{check_design_connectedness}
\title{Check Design Connectedness and Contrast Estimability}
\usage{
check_design_connectedness(C_trt, tol = 1e-08)
}
\arguments{
\item{C_trt}{Symmetric \eqn{t \times t} treatment information matrix (or an \code{agri_design} object).}
\item{tol}{Positive numerical rank tolerance (default \code{1e-8}).}
}
\description{
Determines whether all pairwise treatment contrasts are estimable by verifying
that the rank of the reduced treatment information matrix \eqn{C_{\mathrm{trt}}}
equals \eqn{t - 1} (equivalently, \eqn{\lambda_2(C_{\mathrm{trt}}) > \text{tol}}).
}
\value{
A list containing \code{is_connected} (logical), \code{rank} (integer),
  \code{n_treatments} (integer), \code{lambda_2} (algebraic connectivity),
  and \code{eigenvalues} (ascending numeric vector).
}
\examples{
C_mat <- 4 * (diag(3) - matrix(1/3, 3, 3))
check_design_connectedness(C_mat)
}
