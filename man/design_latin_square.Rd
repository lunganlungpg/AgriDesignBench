% Generated cleanly by scripts/generate_rd.R
\name{design_latin_square}
\alias{design_latin_square}
\title{Generate a Latin Square or Replicated Latin Squares Design}
\usage{
design_latin_square(field, treatments, n_square_rows = 1L, n_square_cols = 1L,
        burn_in = NULL, seed = NULL)
}
\arguments{
\item{field}{An \code{agri_field} object (must be complete rectangular).}
\item{treatments}{An \code{agri_treatments} object (or integer \eqn{t \ge 2}).}
\item{n_square_rows}{Integer number of stacked Latin squares along rows (default \code{1L}).}
\item{n_square_cols}{Integer number of tiled Latin squares along columns (default \code{1L}).}
\item{burn_in}{Optional Markov chain burn-in steps passed to \code{\link{jacobson_matthews_ls}}.}
\item{seed}{Optional integer seed or L'Ecuyer-CMRG RNG vector.}
}
\description{
Generates an exact \eqn{t \times t} Latin Square Design (LSD), or an explicit
\eqn{m_r \times m_c} grid of independent replicated \eqn{t \times t} Latin
squares, sampled uniformly across all isotopy classes via the
Jacobson-Matthews Markov chain.
}
\details{
Strictly enforces the mathematical constraints of a Latin square:
\itemize{
  \item A single Latin square requires \code{field$nrows == t} and
    \code{field$ncols == t}. For example, \eqn{t = 6} treatments on a
    \eqn{12 \times 12} grid cannot form a single Latin square; it must either
    use \code{n_square_rows = 2, n_square_cols = 2} (replicated Latin squares)
    or \code{\link{design_row_column}} (a balanced \eqn{12 \times 12}
    Row-Column frequency square).
  \item In a single Latin square, every treatment appears exactly once in
    every row and once in every column, yielding residual degrees of freedom
    \eqn{(t - 1)(t - 2)} (requiring \eqn{t \ge 3} for non-zero error df).
}
}
\value{
An S3 object of class \code{"agri_design"} with
  \code{design_type = "latin_square"} (when \eqn{m = 1}) or
  \code{"replicated_latin_square"} (when \eqn{m > 1}).
}
\references{
Cochran, W. G., & Cox, G. M. (1957). \emph{Experimental Designs} (2nd ed.).
John Wiley & Sons.

Jacobson, M. T., & Matthews, P. (1996). Generating uniformly distributed random
Latin squares. \emph{Journal of Combinatorial Designs}, 4(6), 405-437.
}
\examples{
fld6 <- create_field_grid(6, 6)
trt6 <- define_treatments(6)
lsd_single <- design_latin_square(fld6, trt6, seed = 7)

fld12 <- create_field_grid(12, 12)
lsd_rep <- design_latin_square(fld12, trt6, n_square_rows = 2, n_square_cols = 2, seed = 7)
}
