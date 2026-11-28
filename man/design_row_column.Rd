% Generated cleanly by scripts/generate_rd.R
\name{design_row_column}
\alias{design_row_column}
\title{Generate a Row-Column Experimental Design}
\usage{
design_row_column(field, treatments, reps = NULL, n_iter = 1500L, seed = NULL)
}
\arguments{
\item{field}{An \code{agri_field} object (must be complete rectangular with \code{nrows >= 2} and \code{ncols >= 2}).}
\item{treatments}{An \code{agri_treatments} object (or integer \eqn{t \ge 2}).}
\item{reps}{Optional integer replication vector of length \eqn{t}. When \code{NULL}, uses equal replication if \eqn{t \mid N}, or near-equal replication \eqn{\lfloor N/t \rfloor, \lceil N/t \rceil}.}
\item{n_iter}{Integer number of pairwise swap iterations for general row-column optimization (default \code{1500L}) or F-square mixing.}
\item{seed}{Optional integer seed or L'Ecuyer-CMRG RNG vector.}
}
\description{
Generates a connected Row-Column Design (RCD) for \eqn{t} treatments on an
\eqn{R \times C} rectangular field, strictly distinct from a \eqn{t \times t}
Latin square when \eqn{R \ne t} or \eqn{C \ne t}.
}
\details{
Supports two mathematically distinct regimes:
\enumerate{
  \item \strong{Balanced Frequency Square (F-square):} When \eqn{t \mid R},
    \eqn{t \mid C}, and equal replication is requested, constructs an exact
    orthogonal F-square \eqn{F(R, C; t)} where every treatment occurs
    \eqn{C/t} times in each row and \eqn{R/t} times in each column
    (\eqn{E_A = E_D = 1}), then applies randomized \eqn{2 \times 2}
    symbol-interchange moves plus independent permutations of all rows,
    columns, and treatment symbols.
  \item \strong{General / Incomplete Row-Column (Youden-type):} When \eqn{R}
    or \eqn{C} is not divisible by \eqn{t} (e.g., \eqn{R < t} or \eqn{C < t}),
    constructs a row- and column-near-balanced starting layout and runs
    randomized coordinate-exchange optimization to maximize canonical
    A-efficiency \eqn{E_A} while strictly verifying connectedness
    (\eqn{\text{rank}(C_{\mathrm{trt}}) = t - 1}) and positive residual df
    (\eqn{(R - 1)(C - 1) - (t - 1) \ge 1}).
}
}
\value{
An S3 object of class \code{"agri_design"} with
  \code{design_type = "row_column"}.
}
\references{
John, J. A., & Williams, E. R. (1995). \emph{Cyclic and Computer Generated
Designs} (2nd ed.). Chapman & Hall.
}
\examples{
fld12 <- create_field_grid(12, 12)
d_fsq <- design_row_column(fld12, 6, seed = 42)
print(d_fsq)

fld4x6 <- create_field_grid(4, 6)
d_youden <- design_row_column(fld4x6, 6, seed = 42)
print(d_youden)
}
