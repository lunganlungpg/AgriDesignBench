% Generated cleanly by scripts/generate_rd.R
\name{sorghum_missing_trial}
\alias{sorghum_missing_trial}
\docType{data}
\title{Calibrated Sorghum 6x8 Row-Column Trial with Spatial Missingness}
\usage{data(sorghum_missing_trial)}
\description{
A synthetic 6-genotype trial on a 6 x 8 row-column grid experiencing
spatially clustered crop failure (12.5\% MAR_spatial missingness) under a
quadratic fertility trend and separable AR(1) x AR(1) errors.
}
\format{
A data frame with 48 rows (plots) and 15 columns including
  \code{is_missing}, \code{y}, \code{y_latent}, and \code{yield_tha}.
}
\source{
Generated reproducibly via \code{data-raw/prepare_datasets.R}.
}
\keyword{datasets}
