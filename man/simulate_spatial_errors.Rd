% Generated cleanly by scripts/generate_rd.R
\name{simulate_spatial_errors}
\alias{simulate_spatial_errors}
\title{Simulate Spatially Correlated and Non-Normal Field Errors}
\usage{
simulate_spatial_errors(cov_spec, n_sim = 1L,
        distribution = c("gaussian", "student_t", "gamma_skewed", "contaminated"),
        dist_params = list(), seed = NULL)
}
\arguments{
\item{cov_spec}{An \code{agri_cov} object returned by \code{\link{build_covariance_matrix}}.}
\item{n_sim}{Positive integer number of error vector realizations (default \code{1L}).}
\item{distribution}{Innovation distribution: \code{"gaussian"} (default), \code{"student_t"} (heavy-tailed, requires \code{df > 2}), \code{"gamma_skewed"} (right-skewed, zero-mean unit-variance), or \code{"contaminated"} (scale-contaminated normal mixture).}
\item{dist_params}{Named list of distribution parameters (\code{df}, \code{shape}, \code{prop}, \code{sd_out}).}
\item{seed}{Optional integer seed or L'Ecuyer-CMRG RNG vector.}
}
\description{
Generates \code{n_sim} realizations of random plot errors
\eqn{\boldsymbol{\varepsilon} \sim (\mathbf{0}, \Sigma)} using the Cholesky
factorization \eqn{\Sigma = U^T U} (\eqn{\boldsymbol{\varepsilon} = U^T \mathbf{z}}),
supporting Gaussian and standardized unit-variance non-normal innovations.
}
\value{
If \code{n_sim == 1L}, a numeric vector of length \eqn{N}; if
  \code{n_sim > 1L}, an \eqn{N \times n_{\mathrm{sim}}} numeric matrix whose
  columns are independent realizations.
}
\examples{
fld <- create_field_grid(6, 6)
cov_obj <- build_covariance_matrix(fld, "ar1xar1", params = list(rho_row = 0.7, rho_col = 0.5))
err <- simulate_spatial_errors(cov_obj, n_sim = 5, seed = 42)
dim(err)
}
