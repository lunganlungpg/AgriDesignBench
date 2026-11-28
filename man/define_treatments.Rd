% Generated cleanly by scripts/generate_rd.R
\name{define_treatments}
\alias{define_treatments}
\alias{print.agri_treatments}
\title{Define Experimental Treatments and True Effect Vector}
\usage{
define_treatments(n_treatments = NULL, effects = NULL, labels = NULL, center = TRUE)

\method{print}{agri_treatments}(x, ...)
}
\arguments{
\item{n_treatments}{Positive integer \eqn{t \ge 2}. Optional if \code{effects} or \code{labels} is supplied.}
\item{effects}{Optional numeric vector of true treatment effects. Defaults to a vector of zeros (global null hypothesis).}
\item{labels}{Optional character vector of unique treatment labels. Defaults to \code{"T1", "T2", ...}.}
\item{center}{Logical; if \code{TRUE} (default), centers \code{effects} to zero mean.}
\item{x}{An \code{agri_treatments} object.}
\item{\dots}{Additional arguments (unused).}
}
\description{
Creates a validated \code{agri_treatments} object storing treatment labels
and true treatment effects \eqn{\tau_1, \dots, \tau_t}. By default, treatment
effects are sum-to-zero centered (\eqn{\sum_{k=1}^t \tau_k = 0}) so that
the overall intercept \eqn{\mu} remains uniquely identifiable while all
pairwise contrasts \eqn{\tau_a - \tau_b} are preserved identically.
}
\value{
An S3 object of class \code{"agri_treatments"}.
}
\examples{
trt <- define_treatments(n_treatments = 6, effects = c(-0.5, -0.5, 0, 0, 0.5, 0.5))
print(trt)
}
