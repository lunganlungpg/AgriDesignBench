% Generated cleanly by scripts/generate_rd.R
\name{simulate_trial_data}
\alias{simulate_trial_data}
\title{Simulate Trial Data from a Design, Trend, Covariance, and Missingness Spec}
\usage{
simulate_trial_data(design, trend_type = "homogeneous", trend_params = list(),
        cov_spec = NULL, error_type = "independent", sigma2 = 1, nugget = 0,
        error_params = list(), distribution = "gaussian", dist_params = list(),
        mu = 0, prop_miss = 0, miss_mechanism = "MCAR", miss_params = list(),
        seed = NULL)
}
\arguments{
\item{design}{An \code{agri_design} object.}
\item{trend_type}{Spatial trend family passed to \code{\link{evaluate_field_trend}}.}
\item{trend_params}{List of trend parameters.}
\item{cov_spec}{Optional pre-built \code{agri_cov} object (avoids repeated Cholesky factorization inside Monte Carlo loops!). When \code{NULL}, builds one from \code{error_type}, \code{sigma2}, \code{nugget}, and \code{error_params}.}
\item{error_type}{Covariance structure name (used when \code{cov_spec = NULL}).}
\item{sigma2}{Marginal error variance (used when \code{cov_spec = NULL}).}
\item{nugget}{Nugget ratio in \eqn{[0, 1)} (used when \code{cov_spec = NULL}).}
\item{error_params}{List of covariance parameters (used when \code{cov_spec = NULL}).}
\item{distribution}{Error distribution passed to \code{\link{simulate_spatial_errors}}.}
\item{dist_params}{Distribution parameter list.}
\item{mu}{Overall intercept \eqn{\mu} (default \code{0.0}).}
\item{prop_miss}{Missing plot proportion in \eqn{[0, 0.5]} (default \code{0.0}).}
\item{miss_mechanism}{Missingness mechanism (\code{"MCAR"}, \code{"MAR_spatial"}, or \code{"MNAR_threshold"}).}
\item{miss_params}{Optional list of missingness parameters.}
\item{seed}{Optional integer seed or L'Ecuyer-CMRG vector (when separate streams are desired, pre-generate errors/missingness or pass \code{seed}).}
}
\description{
Combines a randomized \code{agri_design} layout with a spatial fertility
trend, a spatial covariance specification, optional non-normal innovations,
and a missing-plot mechanism to produce a simulated trial dataset ready for
statistical analysis.
}
\value{
An S3 object of class \code{"agri_trial_data"} containing \code{data}
  (data frame with \code{y}, \code{y_latent}, \code{is_missing}, \code{trend},
  \code{error}, and design factors), \code{design}, \code{cov_spec}, and
  \code{missing_summary}.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6, effects = c(-0.5, -0.5, 0, 0, 0.5, 0.5))
des <- design_rcbd(fld, trt, orientation = "row", seed = 1)
td <- simulate_trial_data(des, trend_type = "linear",
                          trend_params = list(beta_row = 1.5),
                          error_type = "ar1xar1",
                          error_params = list(rho_row = 0.6, rho_col = 0.4),
                          seed = 2)
head(td$data)
}
