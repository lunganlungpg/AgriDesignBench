% Generated cleanly by scripts/generate_rd.R
\name{jacobson_matthews_ls}
\alias{jacobson_matthews_ls}
\title{Sample a Uniformly Distributed Latin Square via Jacobson-Matthews MCMC}
\usage{
jacobson_matthews_ls(t, burn_in = NULL, seed = NULL)
}
\arguments{
\item{t}{Integer order \eqn{t \ge 2}.}
\item{burn_in}{Minimum number of Markov chain steps before accepting a proper Latin square. Defaults to \code{max(200L, 20L * t^3)}.}
\item{seed}{Optional integer seed or L'Ecuyer-CMRG state vector.}
}
\description{
Generates an order-\eqn{t} Latin square uniformly across all isotopy classes
using the ergodic 3D incidence-cube Markov chain of Jacobson & Matthews (1996),
followed by independent random permutations of rows, columns, and symbols.
}
\details{
Permuting rows, columns, and treatment symbols of a single fixed Latin square
samples only one isotopy class (e.g., 1 of 2 classes for \eqn{t=4}, or 1 of 22
classes for \eqn{t=6}). The Jacobson-Matthews chain traverses both proper and
single-\eqn{(-1)} improper \eqn{t \times t \times t} incidence cubes via
\eqn{2 \times 2 \times 2} moves, guaranteeing uniform stationary probability
over the entire space of \eqn{t \times t} Latin squares.
}
\value{
An integer \code{t x t} matrix with entries in \code{1:t}, where
  every row and every column is a permutation of \code{1:t}.
}
\references{
Jacobson, M. T., & Matthews, P. (1996). Generating uniformly distributed random
Latin squares. \emph{Journal of Combinatorial Designs}, 4(6), 405-437.
}
\examples{
L <- jacobson_matthews_ls(4, seed = 123)
L
}
