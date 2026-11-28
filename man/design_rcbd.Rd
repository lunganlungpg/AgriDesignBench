% Generated cleanly by scripts/generate_rd.R
\name{design_rcbd}
\alias{design_rcbd}
\title{Generate a Randomized Complete Block Design (RCBD)}
\usage{
design_rcbd(field, treatments, block_rows = NULL, block_cols = NULL,
        orientation = c("row", "col", "compact"), seed = NULL)
}
\arguments{
\item{field}{An \code{agri_field} object (must be complete rectangular).}
\item{treatments}{An \code{agri_treatments} object (or integer \eqn{t \ge 2}).}
\item{block_rows}{Optional integer height of each block in field rows.}
\item{block_cols}{Optional integer width of each block in field columns.}
\item{orientation}{Block geometry selector when \code{block_rows}/\code{block_cols} are \code{NULL}: \code{"row"} (default), \code{"col"}, or \code{"compact"}.}
\item{seed}{Optional integer seed or L'Ecuyer-CMRG RNG vector.}
}
\description{
Partitions a rectangular \code{agri_field} into \eqn{b} contiguous
rectangular blocks of size \eqn{k = t} (\eqn{b_r \times b_c = t}) and
independently randomizes all \eqn{t} treatments within each block.
}
\details{
Unlike abstract label-only RCBD generators, \code{design_rcbd} enforces
contiguous spatial block geometry: \code{block_rows * block_cols == t},
\code{block_rows | field$nrows}, and \code{block_cols | field$ncols}, so blocks
never silently wrap across row breaks. When \code{block_rows} and
\code{block_cols} are omitted, \code{orientation} selects a valid tiling:
\itemize{
  \item \code{"row"}: \eqn{1 \times t} horizontal blocks along rows.
  \item \code{"col"}: \eqn{t \times 1} vertical blocks down columns.
  \item \code{"compact"}: factor pair \eqn{(b_r, b_c)} with \eqn{b_r b_c = t}
    minimizing perimeter \eqn{b_r + b_c} that cleanly tiles the field grid.
}
}
\value{
An S3 object of class \code{"agri_design"} with \code{design_type = "rcbd"}.
}
\references{
Cochran, W. G., & Cox, G. M. (1957). \emph{Experimental Designs} (2nd ed.).
John Wiley & Sons.
}
\examples{
fld <- create_field_grid(12, 12)
trt <- define_treatments(6)
d_rcbd <- design_rcbd(fld, trt, orientation = "compact", seed = 42)
print(d_rcbd)
}
