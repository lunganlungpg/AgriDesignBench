% Generated cleanly by scripts/generate_rd.R
\name{validate_covariance_matrix}
\alias{validate_covariance_matrix}
\title{Validate a Spatial Covariance Matrix}
\usage{
validate_covariance_matrix(Sigma, tol_sym = 1e-10, tol_pd = 1e-12, max_cond = 1e+10,
        warn_ill_conditioned = TRUE)
}
\arguments{
\item{Sigma}{Numeric square matrix of dimension \eqn{N \times N}.}
\item{tol_sym}{Relative symmetry tolerance (default \code{1e-10}).}
\item{tol_pd}{Relative minimum eigenvalue threshold (default \code{1e-12}).}
\item{max_cond}{Condition number threshold triggering a warning (default \code{1e10}).}
\item{warn_ill_conditioned}{Logical; if \code{TRUE} (default), warns when \eqn{\kappa(\Sigma) > \text{max\_cond}}.}
}
\description{
Verifies that a numeric matrix \code{Sigma} satisfies mathematical symmetry,
positive diagonal entries, strict positive definiteness, and acceptable
numerical conditioning.
}
\details{
Never repairs non-positive-definite matrices silently. If asymmetry exceeds
\code{tol_sym} or the smallest eigenvalue is \eqn{\le \text{tol\_pd} \cdot
\lambda_{\max}}, an informative error is raised. When numerical conditioning
exceeds \code{max_cond}, an explicit warning is issued.
}
\value{
A list containing \code{is_valid}, \code{Sigma} (exact symmetrized
  copy within \code{tol_sym}), \code{min_eigenvalue}, \code{max_eigenvalue},
  and \code{condition_number}.
}
\examples{
S <- diag(4)
validate_covariance_matrix(S)
}
