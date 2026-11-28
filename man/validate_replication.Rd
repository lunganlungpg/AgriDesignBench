% Generated cleanly by scripts/generate_rd.R
\name{validate_replication}
\alias{validate_replication}
\title{Validate Treatment Replication Vector}
\usage{
validate_replication(n_treatments, n_plots, reps = NULL)
}
\arguments{
\item{n_treatments}{Positive integer \eqn{t \ge 2}.}
\item{n_plots}{Positive integer total active plot count \eqn{N}.}
\item{reps}{Optional integer vector of length \eqn{t}. When \code{NULL}, requires \code{n_plots} to be an integer multiple of \code{n_treatments}.}
}
\description{
Checks that an explicit or equal treatment replication vector \eqn{\mathbf{r}}
consists of positive integers summing to \code{n_plots}.
}
\value{
Named integer vector of replications of length \code{n_treatments}.
}
\examples{
validate_replication(6, 144)
}
