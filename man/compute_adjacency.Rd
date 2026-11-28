% Generated cleanly by scripts/generate_rd.R
\name{compute_adjacency}
\alias{compute_adjacency}
\title{Compute Spatial Plot Adjacency Matrix}
\usage{
compute_adjacency(field, type = c("rook", "queen"), row_normalized = FALSE,
        sparse = TRUE)
}
\arguments{
\item{field}{An \code{agri_field} object.}
\item{type}{Adjacency definition: \code{"rook"} (default) or \code{"queen"}.}
\item{row_normalized}{Logical; if \code{TRUE}, divides each row with positive degree by its number of neighbors (row-stochastic weights).}
\item{sparse}{Logical; if \code{TRUE} (default), returns a sparse \code{dgCMatrix} via \code{Matrix::Matrix}; otherwise returns a base numeric matrix.}
}
\description{
Builds the \eqn{N \times N} spatial neighborhood matrix for an
\code{agri_field} object using Rook (\eqn{|r_a-r_b| + |c_a-c_b| = 1}) or
Queen (\eqn{\max(|r_a-r_b|, |c_a-c_b|) = 1}) contiguity.
}
\value{
An \eqn{N \times N} symmetric adjacency matrix (or row-normalized
  weight matrix when \code{row_normalized = TRUE}).
}
\examples{
fld <- create_field_grid(4, 4)
W <- compute_adjacency(fld, type = "rook", sparse = FALSE)
sum(W) / 2
}
