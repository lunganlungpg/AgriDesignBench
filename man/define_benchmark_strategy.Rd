% Generated cleanly by scripts/generate_rd.R
\name{define_benchmark_strategy}
\alias{define_benchmark_strategy}
\title{Define a Competing (Design, Analysis Model) Benchmark Strategy}
\usage{
define_benchmark_strategy(name, design_fn, design_args = list(),
        model_type = "auto", spatial_nuisance = "none", allow_misspecified = FALSE)
}
\arguments{
\item{name}{Unique character name for the strategy.}
\item{design_fn}{Design generator function (e.g., \code{\link{design_crd}}, \code{\link{design_rcbd}}, \code{\link{design_latin_square}}, \code{\link{design_row_column}}).}
\item{design_args}{Named list of extra arguments passed to \code{design_fn} (excluding \code{field}, \code{treatments}, and \code{seed}).}
\item{model_type}{Analysis model specification passed to \code{\link{fit_design_model}} (default \code{"auto"}).}
\item{spatial_nuisance}{Passed to \code{\link{fit_design_model}}.}
\item{allow_misspecified}{Passed to \code{\link{fit_design_model}}.}
}
\description{
Pairs an experimental design generator function (with its arguments) and an
analysis model specification so design effects and model-fitting effects can
be benchmarked independently.
}
\value{
An S3 object of class \code{"agri_strategy"}.
}
\examples{
st <- define_benchmark_strategy("rcbd_row_lm", design_rcbd,
                                design_args = list(orientation = "row"),
                                model_type = "lm_rcbd")
}
