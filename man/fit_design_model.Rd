% Generated cleanly by scripts/generate_rd.R
\name{fit_design_model}
\alias{fit_design_model}
\alias{print.agri_fit}
\title{Fit a Statistical Analysis Model to Trial Data}
\usage{
fit_design_model(trial_data, model_type = "auto", design = NULL,
        spatial_nuisance = c("none", "linear_trend", "design_strata"),
        allow_misspecified = FALSE, backend = c("auto", "native", "lme4", "SpATS"))

\method{print}{agri_fit}(x, ...)
}
\arguments{
\item{trial_data}{An \code{agri_trial_data} object (from \code{\link{simulate_trial_data}}) or a data frame containing \code{y} and matching factor columns.}
\item{model_type}{Analysis model specification: \code{"auto"} (default, design-consistent primary model), \code{"lm_crd"}, \code{"lm_rcbd"}, \code{"lm_lsd"}, \code{"lm_rowcol"}, \code{"lm_alpha_intra"}, \code{"lmm_block"}, \code{"lmm_rowcol"}, \code{"gls_ar1xar1"}, \code{"gls_exp"}, \code{"gls_gaus"}, \code{"gls_ar1_row"}, or \code{"spline_2d"}.}
\item{design}{Optional \code{agri_design} object when \code{trial_data} is a plain data frame.}
\item{spatial_nuisance}{Fixed nuisance covariates included in spatial models (\code{"gls_*"} / \code{"spline_2d"}): \code{"none"} (default), \code{"linear_trend"}, or \code{"design_strata"}.}
\item{allow_misspecified}{Logical; permit deliberately misspecified model pairings (default \code{FALSE}).}
\item{backend}{Optional backend preference (\code{"auto"}, \code{"native"}, \code{"lme4"}, \code{"SpATS"}).}
\item{x}{An \code{agri_fit} object.}
\item{\dots}{Additional arguments (unused).}
}
\description{
Fits classical ANOVA/Type III linear models, mixed-effects REML models,
exact 2D separable spatial GLS/REML models with Kenward-Roger degrees of
freedom, or 2D penalized spline spatial models to simulated or observed
agricultural trial data.
}
\details{
Performs a mandatory pre-fit connectedness and estimability check on the
observed (non-missing) plots. If missing plots render any treatment contrast
non-estimable, returns a structured \code{agri_fit} object with
\code{status = "disconnected_design"} rather than crashing or silently dropping
treatments. Never silently discards non-converged fits.
}
\value{
An S3 object of class \code{"agri_fit"} containing \code{status},
  \code{converged}, \code{estimable}, \code{tau_hat}, \code{vcov_tau},
  \code{df_method}, \code{df_scalar}, \code{kr_info}, \code{residuals_raw},
  \code{residuals_norm}, \code{model_type}, \code{runtime_sec}, and
  \code{fit_object}.
}
\references{
Gilmour, A. R., Cullis, B. R., & Verbyla, A. P. (1997). Accounting for natural
and extraneous variation in the analysis of field experiments. \emph{JABES},
2(3), 269-293.

Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects
from restricted maximum likelihood. \emph{Biometrics}, 53(3), 983-997.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6, effects = c(-0.5, -0.5, 0, 0, 0.5, 0.5))
des <- design_latin_square(fld, trt, seed = 1)
td <- simulate_trial_data(des, seed = 2)
fit <- fit_design_model(td, model_type = "auto")
print(fit)
}
