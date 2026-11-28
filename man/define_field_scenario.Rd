% Generated cleanly by scripts/generate_rd.R
\name{define_field_scenario}
\alias{define_field_scenario}
\title{Define a Simulation Field Scenario}
\usage{
define_field_scenario(name, field, treatments, trend_type = "homogeneous",
        trend_params = list(), error_type = "independent", sigma2 = 1, nugget = 0,
        error_params = list(), distribution = "gaussian", dist_params = list(),
        mu = 0, prop_miss = 0, miss_mechanism = "MCAR", miss_params = list())
}
\arguments{
\item{name}{Unique character identifier for the scenario.}
\item{field}{An \code{agri_field} object.}
\item{treatments}{An \code{agri_treatments} object.}
\item{trend_type}{Fertility trend family passed to \code{\link{evaluate_field_trend}}.}
\item{trend_params}{List of trend parameters.}
\item{error_type}{Covariance structure passed to \code{\link{build_covariance_matrix}}.}
\item{sigma2}{Marginal error variance (default \code{1.0}).}
\item{nugget}{Nugget variance fraction in \eqn{[0, 1)} (default \code{0.0}).}
\item{error_params}{List of spatial covariance parameters.}
\item{distribution}{Error distribution (\code{"gaussian"}, \code{"student_t"}, \code{"gamma_skewed"}, \code{"contaminated"}).}
\item{dist_params}{Distribution parameter list.}
\item{mu}{Overall baseline mean (default \code{0.0}).}
\item{prop_miss}{Missing plot proportion in \eqn{[0, 0.5]} (default \code{0.0}).}
\item{miss_mechanism}{Missingness mechanism (\code{"MCAR"}, \code{"MAR_spatial"}, or \code{"MNAR_threshold"}).}
\item{miss_params}{List of missingness parameters.}
}
\description{
Creates a validated simulation scenario combining field geometry, treatment
effects, fertility trend, spatial covariance structure, error distribution,
and missingness mechanism. Precomputes and caches the covariance matrix and
its Cholesky factor for fast Monte Carlo execution.
}
\value{
An S3 object of class \code{"agri_scenario"}.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6)
sc <- define_field_scenario("spatial", fld, trt, error_type = "ar1xar1",
                            error_params = list(rho_row = 0.7, rho_col = 0.5), nugget = 0.2)
}
