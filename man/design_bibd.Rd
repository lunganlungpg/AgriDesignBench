% Generated cleanly by scripts/generate_rd.R
\name{design_bibd}
\alias{design_bibd}
\title{Generate a Balanced Incomplete Block Design (BIBD)}
\usage{
design_bibd(treatments, k, b = NULL, r = NULL, lambda = NULL, field = NULL,
        block_rows = NULL, block_cols = NULL, seed = NULL)
}
\arguments{
\item{treatments}{An \code{agri_treatments} object or integer \eqn{v \ge 3}.}
\item{k}{Integer block size (\eqn{2 \le k < v}).}
\item{b}{Optional integer number of blocks.}
\item{r}{Optional integer number of replicates per treatment.}
\item{lambda}{Optional integer pairwise concurrence.}
\item{field}{Optional \code{agri_field} object of size \eqn{b \cdot k}. When \code{NULL}, creates a \eqn{b \times k} field grid (each row is a block).}
\item{block_rows}{Optional tile height if mapping onto a general rectangular \code{field} (defaults to \code{1L} when \code{field$nrows == b && field$ncols == k}).}
\item{block_cols}{Optional tile width if mapping onto a general rectangular \code{field}.}
\item{seed}{Optional integer seed or L'Ecuyer-CMRG RNG vector.}
}
\description{
Constructs and randomizes a Balanced Incomplete Block Design
\eqn{\mathrm{BIBD}(v, b, r, k, \lambda)} with strict algebraic and
combinatorial existence verification.
}
\details{
Enforces all necessary BIBD conditions prior to construction:
\enumerate{
  \item \eqn{2 \le k < v}, with positive integer \eqn{b, r, \lambda}.
  \item \eqn{v r = b k = N}.
  \item \eqn{\lambda (v - 1) = r (k - 1)}.
  \item Fisher's inequality: \eqn{b \ge v}.
  \item Bruck-Ryser-Chowla theorem for symmetric designs (\eqn{v = b}).
}
Once constructed, the incidence matrix \eqn{N_{\mathrm{inc}} \in \{0,1\}^{v \times b}}
is verified identically against \eqn{N_{\mathrm{inc}} N_{\mathrm{inc}}^T =
(r - \lambda)I_v + \lambda J_v}. Any infeasible parameter specification raises
an explicit error rather than returning an unbalanced design.
}
\value{
An S3 object of class \code{"agri_design"} with \code{design_type = "bibd"}.
}
\references{
Cochran, W. G., & Cox, G. M. (1957). \emph{Experimental Designs} (2nd ed.).
John Wiley & Sons.
}
\examples{
d_fano <- design_bibd(treatments = 7, k = 3, b = 7, seed = 101)
print(d_fano)

d_6 <- design_bibd(treatments = 6, k = 3, lambda = 2, seed = 101)
print(d_6)
}
