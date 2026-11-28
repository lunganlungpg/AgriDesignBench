% Generated cleanly by scripts/generate_rd.R
\name{design_crd}
\alias{design_crd}
\alias{print.agri_design}
\alias{summary.agri_design}
\title{Generate a Completely Randomized Design (CRD)}
\usage{
design_crd(field, treatments, reps = NULL, seed = NULL)

\method{print}{agri_design}(x, ...)

\method{summary}{agri_design}(object, ...)
}
\arguments{
\item{field}{An \code{agri_field} object.}
\item{treatments}{An \code{agri_treatments} object (or integer \eqn{t \ge 2}).}
\item{reps}{Optional positive integer replication vector of length \eqn{t}. Defaults to equal replication \code{field$n_plots / t}.}
\item{seed}{Optional integer seed or L'Ecuyer-CMRG RNG vector.}
\item{x}{An \code{agri_design} object.}
\item{\dots}{Additional arguments (unused).}
\item{object}{An \code{agri_design} object.}
}
\description{
Allocates \eqn{t} treatments to \eqn{N} active plots of an \code{agri_field}
completely at random with uniform probability over all
\eqn{N! / \prod_{k=1}^t r_k!} admissible assignments.
}
\details{
A CRD imposes no blocking restrictions and requires only \eqn{\sum_{k=1}^t r_k = N}
with \eqn{r_k \ge 1} (or \eqn{N > t} for positive error degrees of freedom in
classical ANOVA). When \code{reps = NULL}, equal replication \eqn{r = N / t}
is enforced.
}
\value{
An S3 object of class \code{"agri_design"} with \code{design_type = "crd"}.
}
\references{
Cochran, W. G., & Cox, G. M. (1957). \emph{Experimental Designs} (2nd ed.).
John Wiley & Sons.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6)
d_crd <- design_crd(fld, trt, seed = 101)
print(d_crd)
}
