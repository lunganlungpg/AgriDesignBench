% Generated cleanly by scripts/generate_rd.R
\name{format_benchmark_table}
\alias{format_benchmark_table}
\title{Format a Publication-Ready Benchmark Summary Table}
\usage{
format_benchmark_table(bench_summary, digits = 3L)
}
\arguments{
\item{bench_summary}{An \code{agri_bench_summary} data frame (or \code{agri_benchmark} object).}
\item{digits}{Integer decimal precision (default \code{3L}).}
}
\description{
Formats an \code{agri_bench_summary} data frame into concise
\code{estimate (MCSE)} text columns for reporting.
}
\value{
A formatted data frame.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6)
sc <- define_field_scenario("homog", fld, trt)
st <- define_benchmark_strategy("crd_lm", design_crd, model_type = "lm_crd")
res <- run_benchmark(list(sc), list(st), n_iter = 10, verbose = FALSE)
format_benchmark_table(res)
}
