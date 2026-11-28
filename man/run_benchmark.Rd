% Generated cleanly by scripts/generate_rd.R
\name{run_benchmark}
\alias{run_benchmark}
\alias{print.agri_benchmark}
\title{Run a Reproducible Monte Carlo Design Benchmarking Study}
\usage{
run_benchmark(scenarios, strategies, n_iter = 1000L, alpha = 0.05,
        contrasts = "pairwise", p_adjust = "holm", fixed_layouts = FALSE,
        n_cores = 1L, master_seed = 2026L, baseline_strategy = NULL, verbose = TRUE)

\method{print}{agri_benchmark}(x, ...)
}
\arguments{
\item{scenarios}{List of \code{agri_scenario} objects (or a single \code{agri_scenario}).}
\item{strategies}{List of \code{agri_strategy} objects (or a single \code{agri_strategy}).}
\item{n_iter}{Positive integer number of Monte Carlo iterations (default \code{1000L}).}
\item{alpha}{Significance level in \eqn{(0, 1)} (default \code{0.05}).}
\item{contrasts}{Contrast type passed to \code{\link{estimate_contrasts}} (default \code{"pairwise"}).}
\item{p_adjust}{Multiplicity adjustment method (default \code{"holm"}).}
\item{fixed_layouts}{Logical; if \code{FALSE} (default), re-randomizes designs on every iteration; if \code{TRUE}, holds one layout fixed per strategy to inspect conditional layout bias.}
\item{n_cores}{Positive integer worker count for parallel PSOCK execution (default \code{1L}).}
\item{master_seed}{Integer master seed for L'Ecuyer-CMRG streams (default \code{2026L}).}
\item{baseline_strategy}{Optional baseline strategy name for Relative Efficiency calculations.}
\item{verbose}{Logical; print progress updates (default \code{TRUE}).}
\item{x}{An \code{agri_benchmark} object.}
\item{\dots}{Additional arguments (unused).}
}
\description{
Executes a Common Random Numbers (CRN) Monte Carlo simulation comparing
competing \code{agri_strategy} design-and-analysis pairs across one or more
\code{agri_scenario} field environments.
}
\details{
Uses independent L'Ecuyer-CMRG sub-streams assigned deterministically per
iteration \eqn{m \in \{1, \dots, M\}} and component (field error, missingness
mask, and design randomization), guaranteeing bitwise-identical results across
sequential (\code{n_cores = 1}) and parallel PSOCK (\code{n_cores > 1}) runs.

By default (\code{fixed_layouts = FALSE}), a fresh randomization of each
design is drawn on every iteration \eqn{m} (unconditional pre-planting
operating characteristics), while all designs on iteration \eqn{m} experience
the exact same field error vector \eqn{\boldsymbol{\varepsilon}^{(m)}}.
}
\value{
An S3 object of class \code{"agri_benchmark"} containing
  \code{summary} (\code{agri_bench_summary} table), \code{records} (raw
  iteration arrays), and simulation metadata.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6, effects = c(-0.5, -0.5, 0, 0, 0.5, 0.5))
sc <- define_field_scenario("linear", fld, trt, trend_type = "linear",
                            trend_params = list(beta_row = 2))
st_crd <- define_benchmark_strategy("crd", design_crd, model_type = "lm_crd")
st_rcbd <- define_benchmark_strategy("rcbd", design_rcbd,
                                     design_args = list(orientation = "row"),
                                     model_type = "lm_rcbd")
res <- run_benchmark(list(sc), list(st_crd, st_rcbd), n_iter = 25, verbose = FALSE)
format_benchmark_table(res)
}
