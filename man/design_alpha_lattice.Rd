% Generated cleanly by scripts/generate_rd.R
\name{design_alpha_lattice}
\alias{design_alpha_lattice}
\title{Generate an Alpha-Lattice Resolvable Incomplete Block Design}
\usage{
design_alpha_lattice(treatments, k, r, field = NULL, rep_rows = NULL,
        rep_cols = NULL, block_rows = NULL, block_cols = NULL, seed = NULL)
}
\arguments{
\item{treatments}{An \code{agri_treatments} object or integer \eqn{v \ge 4}.}
\item{k}{Integer block size (\eqn{2 \le k < v}, must divide \eqn{v}).}
\item{r}{Integer number of complete replicates (\eqn{r \ge 2}).}
\item{field}{Optional complete rectangular \code{agri_field} of size \eqn{r \cdot v}. When \code{NULL}, defaults to an \eqn{(r \cdot s) \times k} grid (one incomplete block per row, contiguous \eqn{s}-row replicates).}
\item{rep_rows}{Optional replicate height in field rows.}
\item{rep_cols}{Optional replicate width in field columns.}
\item{block_rows}{Optional incomplete-block height inside each replicate.}
\item{block_cols}{Optional incomplete-block width inside each replicate.}
\item{seed}{Optional integer seed or L'Ecuyer-CMRG RNG vector.}
}
\description{
Generates a resolvable alpha-lattice design (Patterson & Williams, 1976) for
\eqn{v = s \cdot k} treatments in \eqn{r} complete replicates, each
partitioned into \eqn{s} contiguous incomplete blocks of size \eqn{k}.
}
\details{
For balanced equal-block-size alpha-designs, \eqn{v} must factor as
\eqn{v = s \cdot k} with \eqn{s \ge 2} and \eqn{k \ge 2} (prime \eqn{v}
cannot be factored into equal incomplete blocks). A \eqn{k \times r}
generating array \eqn{\mathbf{A}} over \eqn{\mathbb{Z}_s} constructs
incomplete blocks per replicate via cyclic shifts; the algorithm selects a
generating array achieving \eqn{\alpha(0, 1)} concurrence when feasible
(or minimal pairwise concurrence variance \eqn{\alpha(0, 1, 2)} otherwise),
strictly verifies resolvability and connectedness, and tiles replicates and
blocks onto contiguous rectangular regions of \code{field}.
}
\value{
An S3 object of class \code{"agri_design"} with
  \code{design_type = "alpha_lattice"}.
}
\references{
Patterson, H. D., & Williams, E. R. (1976). A new class of resolvable
incomplete block designs. \emph{Biometrika}, 63(1), 83-92.
}
\examples{
d_alpha <- design_alpha_lattice(treatments = 12, k = 3, r = 3, seed = 15)
print(d_alpha)
}
