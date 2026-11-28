% Generated cleanly by scripts/generate_rd.R
\name{diagnose_fit}
\alias{diagnose_fit}
\title{Statistical and Spatial Model Diagnostics}
\usage{
diagnose_fit(fit)
}
\arguments{
\item{fit}{An \code{agri_fit} object from \code{\link{fit_design_model}}.}
}
\description{
Evaluates residual assumptions and spatial structure for a fitted
\code{agri_fit} model, reporting Shapiro-Wilk normality, Brown-Forsythe
median-centered variance homogeneity across treatments, Rook-neighborhood
Moran's \emph{I} on both raw and whitened residuals, outlier flags, and an
empirical omnidirectional semivariogram.
}
\value{
A list containing \code{normality}, \code{homoscedasticity},
  \code{morans_i_raw}, \code{morans_i_norm}, \code{outliers}, and
  \code{semivariogram}.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6)
des <- design_rcbd(fld, trt, orientation = "row", seed = 1)
td <- simulate_trial_data(des, seed = 2)
fit <- fit_design_model(td)
diag_res <- diagnose_fit(fit)
diag_res$morans_i_raw
}
