% Generated cleanly by scripts/generate_rd.R
\name{randomize_permutation}
\alias{randomize_permutation}
\title{Generate a Uniform Random Permutation}
\usage{
randomize_permutation(n, seed = NULL)
}
\arguments{
\item{n}{Positive integer length of permutation.}
\item{seed}{Optional integer seed (or L'Ecuyer-CMRG state vector). Global RNG state is restored on exit when provided.}
}
\description{
Generates a uniform random permutation of \code{1:n} using R's RNG with
optional isolated seeding.
}
\value{
Integer vector permuting \code{1:n}.
}
\examples{
randomize_permutation(6, seed = 101)
}
