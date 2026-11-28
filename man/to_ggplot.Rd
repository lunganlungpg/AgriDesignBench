% Generated cleanly by scripts/generate_rd.R
\name{to_ggplot}
\alias{to_ggplot}
\title{Convert AgriDesignBench Objects into ggplot2 Graphics}
\usage{
to_ggplot(x, layer = "treatment", metric = "rmse")
}
\arguments{
\item{x}{An \code{agri_design}, \code{agri_trial_data}, or \code{agri_benchmark} object.}
\item{layer}{Spatial column for \code{agri_trial_data} heatmaps: \code{"y"}, \code{"trend"}, \code{"error"}, or \code{"treatment"}.}
\item{metric}{Benchmark metric column when \code{x} is an \code{agri_benchmark} object.}
}
\description{
Optional adapter that converts an \code{agri_design}, \code{agri_trial_data},
or \code{agri_benchmark} object into a customizable \pkg{ggplot2} graphic
when \pkg{ggplot2} is installed.
}
\value{
A \code{ggplot} object.
}
\examples{
if (requireNamespace("ggplot2", quietly = TRUE)) {
  fld <- create_field_grid(6, 6)
  des <- design_rcbd(fld, 6, orientation = "compact", seed = 1)
  to_ggplot(des)
}
}
