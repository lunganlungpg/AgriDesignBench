% Generated cleanly by scripts/generate_rd.R
\name{summarize_simulation_metrics}
\alias{summarize_simulation_metrics}
\title{Summarize Monte Carlo Simulation Operating Characteristics and MCSEs}
\usage{
summarize_simulation_metrics(records, baseline_strategy = NULL)
}
\arguments{
\item{records}{List of per-(scenario, strategy) simulation records produced by \code{\link{run_benchmark}}.}
\item{baseline_strategy}{Optional character name of the reference strategy for Relative Efficiency computation (defaults to the first strategy in each scenario).}
}
\description{
Computes estimation, hypothesis-testing, interval-estimation, and
computational performance metrics with exact Monte Carlo Standard Errors
(MCSEs) from raw simulation records, explicitly tracking convergence and
connectedness failures without silent omission.
}
\details{
Follows the simulation-study reporting standards of Morris, White, & Crowther
(2019). For contrast-level metrics averaged across \eqn{q} correlated
treatment contrasts within iteration \eqn{m}, MCSEs are computed from the
empirical variance of per-iteration contrast averages \eqn{\bar{Z}_m} across
\eqn{M_{\mathrm{valid}}} converged iterations:
\deqn{\mathrm{MCSE}(\bar{Z}) = \sqrt{\frac{\widehat{\mathrm{Var}}_m(\bar{Z}_m)}{M_{\mathrm{valid}}}}.}
Relative efficiency compares mean MSE (and empirical contrast variance)
against a reference \code{baseline_strategy} within each scenario, scaled by
experimental plot-budget ratio \eqn{N_0 / N} whenever designs differ in
total sample size.
}
\value{
A data frame of class \code{"agri_bench_summary"} containing one row
  per \code{(scenario, strategy)} pair with operating characteristics and
  MCSEs.
}
\references{
Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
studies to evaluate statistical methods. \emph{Statistics in Medicine},
38(11), 2074-2102.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6, effects = rep(0, 6))
sc <- define_field_scenario("homog", fld, trt)
st <- define_benchmark_strategy("crd_lm", design_crd, model_type = "lm_crd")
res <- run_benchmark(list(sc), list(st), n_iter = 20, verbose = FALSE)
res$summary[, c("scenario", "strategy", "convergence_rate", "global_rejection_rate")]
}
