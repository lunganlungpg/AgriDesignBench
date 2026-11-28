% Generated cleanly by scripts/generate_rd.R
\name{plot_benchmark_metrics}
\alias{plot_benchmark_metrics}
\alias{plot.agri_benchmark}
\title{Plot Monte Carlo Benchmark Performance Graphs with Uncertainty Intervals}
\usage{
plot_benchmark_metrics(x,
        metric = c("rmse", "global_power", "global_type1_error", "ci_coverage", 
        "relative_efficiency_mse", "se_ratio"),scenarios = NULL, main = NULL, ...)

\method{plot}{agri_benchmark}(x, ...)
}
\arguments{
\item{x}{An \code{agri_benchmark} object or \code{agri_bench_summary} data frame.}
\item{metric}{Metric column name to display: one of \code{"rmse"}, \code{"global_power"}, \code{"global_type1_error"}, \code{"ci_coverage"}, \code{"relative_efficiency_mse"}, or \code{"se_ratio"}.}
\item{scenarios}{Optional character vector filtering scenario names.}
\item{main}{Optional plot title.}
\item{\dots}{Additional arguments reserved for S3 compatibility.}
}
\description{
Generates grouped bar graphs with \eqn{\pm 1.96 \times \text{MCSE}} error
bars and nominal calibration reference lines across scenarios and
design-by-analysis strategies.
}
\value{
Invisibly returns \code{x}.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6, effects = c(-0.6, -0.6, 0, 0, 0.6, 0.6))
sc <- define_field_scenario("Linear", fld, trt, trend_type = "linear",
                            trend_params = list(beta_row = 2.0))
sts <- list(
  define_benchmark_strategy("CRD::OLS", design_crd, model_type = "lm_crd"),
  define_benchmark_strategy("RCBD::OLS", design_rcbd, model_type = "lm_rcbd")
)
b <- run_benchmark(list(sc), sts, n_iter = 20, verbose = FALSE)
plot_benchmark_metrics(b, metric = "rmse")
}
