% Generated cleanly by scripts/generate_rd.R
\name{wheat_rowcol_trial}
\alias{wheat_rowcol_trial}
\docType{data}
\title{Calibrated Wheat 12x12 Row-Column Spatial Trial Dataset}
\usage{data(wheat_rowcol_trial)}
\description{
A synthetic agricultural field trial dataset generated deterministically from
a 12 x 12 balanced row-column F-square design with six nitrogen treatments,
a north-south linear soil fertility gradient, and separable
AR(1) x AR(1) + nugget spatial errors.
}
\format{
A data frame with 144 rows (plots) and 14 columns including
  \code{plot_id}, \code{row}, \code{col}, \code{x}, \code{y},
  \code{row_factor}, \code{col_factor}, \code{treatment}, \code{y}, and
  \code{yield_tha}. Ground-truth parameters are attached in
  \code{attr(wheat_rowcol_trial, "dgp_truth")}.
}
\source{
Generated reproducibly via \code{data-raw/prepare_datasets.R}.
}
\keyword{datasets}
