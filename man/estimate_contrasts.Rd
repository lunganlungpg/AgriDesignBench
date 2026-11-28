% Generated cleanly by scripts/generate_rd.R
\name{estimate_contrasts}
\alias{estimate_contrasts}
\title{Estimate Treatment Contrasts, Standard Errors, Confidence Intervals, and Tests}
\usage{
estimate_contrasts(fit, contrasts = "pairwise", ref = 1L, alpha = 0.05,
        p_adjust = c("holm", "BH", "bonferroni", "none"))
}
\arguments{
\item{fit}{An \code{agri_fit} object returned by \code{\link{fit_design_model}}.}
\item{contrasts}{Either a contrast type string (\code{"pairwise"}, \code{"control"}, \code{"helmert"}) or a numeric contrast matrix \eqn{\mathbf{K}} with \code{n_treatments} columns and zero row sums.}
\item{ref}{Reference treatment index or label when \code{contrasts = "control"}.}
\item{alpha}{Significance level in \eqn{(0, 1)} (default \code{0.05}).}
\item{p_adjust}{Multiplicity adjustment method passed to \code{stats::p.adjust} (\code{"holm"}, \code{"BH"}, \code{"bonferroni"}, \code{"none"}).}
}
\description{
Computes point estimates, standard errors, Satterthwaite/Kenward-Roger (1997)
or exact degrees of freedom, confidence intervals, multiplicity-adjusted
p-values, and the global omnibus \eqn{F}-test from an \code{agri_fit} object.
}
\value{
An S3 object of class \code{"agri_contrasts"} containing:
\describe{
  \item{status}{Fit status propagated from \code{fit}.}
  \item{converged}{Logical.}
  \item{table}{Data frame of contrast estimates, SEs, df, t-statistics,
    unadjusted and adjusted p-values, and \eqn{(1-\alpha)} confidence bounds.}
  \item{global_test}{List with \code{f_stat}, \code{df1}, \code{df2},
    \code{p_value} for \eqn{H_0: \tau_1 = \dots = \tau_t}.}
  \item{K}{Contrast matrix used.}
}
}
\references{
Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects
from restricted maximum likelihood. \emph{Biometrics}, 53(3), 983-997.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6, effects = c(-0.5, -0.5, 0, 0, 0.5, 0.5))
des <- design_rcbd(fld, trt, orientation = "row", seed = 1)
td <- simulate_trial_data(des, seed = 2)
fit <- fit_design_model(td)
ct <- estimate_contrasts(fit)
ct$global_test
}
