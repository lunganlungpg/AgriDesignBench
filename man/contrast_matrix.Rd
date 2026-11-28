% Generated cleanly by scripts/generate_rd.R
\name{contrast_matrix}
\alias{contrast_matrix}
\title{Build Treatment Contrast Matrix}
\usage{
contrast_matrix(treatments, type = c("pairwise", "control", "helmert", "custom"),
        ref = 1L, custom_matrix = NULL)
}
\arguments{
\item{treatments}{Either an \code{agri_treatments} object or a positive integer \eqn{t \ge 2}.}
\item{type}{Contrast family: \code{"pairwise"} (default), \code{"control"}, \code{"helmert"}, or \code{"custom"}.}
\item{ref}{Integer index or label of the reference/control level when \code{type = "control"}.}
\item{custom_matrix}{Optional numeric matrix with \eqn{t} columns when \code{type = "custom"}.}
}
\description{
Constructs a validated contrast matrix \eqn{\mathbf{K} \in \mathbb{R}^{q \times t}}
satisfying \eqn{\mathbf{K}\mathbf{1}_t = \mathbf{0}_q} for all-pairwise
differences, treatment-vs-control comparisons, Helmert contrasts, or a
user-supplied matrix.
}
\value{
A numeric matrix \code{K} with \eqn{t} columns and named rows.
}
\examples{
trt <- define_treatments(4)
K <- contrast_matrix(trt, type = "pairwise")
rowSums(K)
}
