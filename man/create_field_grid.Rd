% Generated cleanly by scripts/generate_rd.R
\name{create_field_grid}
\alias{create_field_grid}
\alias{print.agri_field}
\title{Create a Rectangular or Masked Agricultural Field Grid}
\usage{
create_field_grid(nrows, ncols, row_spacing = 1, col_spacing = 1,
        active_mask = NULL,
        plot_id_order = c("row_major", "serpentine", "col_major"))

\method{print}{agri_field}(x, ...)
}
\arguments{
\item{nrows}{Positive integer number of field rows.}
\item{ncols}{Positive integer number of field columns.}
\item{row_spacing}{Positive numeric length of one plot along the row axis.}
\item{col_spacing}{Positive numeric width of one plot along the column axis.}
\item{active_mask}{Optional logical matrix of dimension \code{c(nrows, ncols)} indicating active plots (\code{TRUE}) versus unusable/excluded plots (\code{FALSE}). Defaults to a complete rectangle.}
\item{plot_id_order}{Ordering convention for assigning \code{plot_id}: \code{"row_major"} (default), \code{"serpentine"} (alternating column direction across consecutive rows), or \code{"col_major"}.}
\item{x}{An \code{agri_field} object.}
\item{\dots}{Additional arguments (unused).}
}
\description{
Constructs an \code{agri_field} object representing an agricultural field
trial layout of \code{nrows} by \code{ncols} experimental plots, with
configurable physical plot dimensions, optional irregular boundary masks,
and row-major, column-major, or serpentine plot numbering.
}
\details{
For an active plot \eqn{p \in \{1, \dots, N\}} at grid index
\eqn{(r_p, c_p)}, physical centroid coordinates are defined as
\deqn{x_p = (r_p - 0.5)\,\Delta_r, \qquad y_p = (c_p - 0.5)\,\Delta_c,}
where \eqn{\Delta_r} is \code{row_spacing} and \eqn{\Delta_c} is
\code{col_spacing}. Normalized coordinates \code{x_norm} and \code{y_norm}
map row and column indices linearly onto \eqn{[-1, 1]} (or \eqn{0} when the
corresponding dimension has length 1) for scale-invariant fertility trend
specification.
}
\value{
An S3 object of class \code{"agri_field"} containing:
\describe{
  \item{plots}{Data frame with columns \code{plot_id}, \code{row},
    \code{col}, \code{x}, \code{y}, \code{x_norm}, \code{y_norm}.}
  \item{nrows, ncols}{Grid dimensions.}
  \item{n_plots}{Number of active plots \eqn{N}.}
  \item{row_spacing, col_spacing}{Physical plot dimensions.}
  \item{active_mask}{Logical \code{nrows x ncols} matrix.}
  \item{is_rectangular}{Logical scalar indicating whether all
    \code{nrows * ncols} plots are active.}
  \item{plot_id_order}{Plot ordering convention.}
}
}
\references{
Cochran, W. G., & Cox, G. M. (1957). \emph{Experimental Designs} (2nd ed.).
John Wiley & Sons.
}
\examples{
fld <- create_field_grid(nrows = 6, ncols = 6, row_spacing = 2, col_spacing = 1)
print(fld)
}
