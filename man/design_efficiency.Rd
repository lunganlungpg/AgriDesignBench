% Generated cleanly by scripts/generate_rd.R
\name{design_efficiency}
\alias{design_efficiency}
\title{Compute Canonical A- and D-Efficiency Factors}
\usage{
design_efficiency(C_trt, reps, tol = 1e-08)
}
\arguments{
\item{C_trt}{Symmetric \eqn{t \times t} reduced treatment information matrix.}
\item{reps}{Positive integer replication vector of length \eqn{t}.}
\item{tol}{Numerical tolerance for zero eigenvalue detection.}
}
\description{
Evaluates canonical A-efficiency and D-efficiency of a connected experimental
design relative to an orthogonal equireplicated design with identical
treatment replication vector \eqn{\mathbf{r}}.
}
\details{
For equireplicated designs with common replication \eqn{r}, non-zero
eigenvalues \eqn{\lambda_2 \le \dots \le \lambda_t} of \eqn{C_{\mathrm{trt}}}
satisfy:
\deqn{E_A = \frac{t - 1}{r \sum_{k=2}^t \lambda_k^{-1}}, \qquad
      E_D = \frac{1}{r} \left(\prod_{k=2}^t \lambda_k\right)^{1/(t-1)}.}
For unequally replicated designs, efficiency is normalized against the
unblocked CRD information matrix \eqn{C_{\mathrm{CRD}} = \text{diag}(\mathbf{r}) -
\mathbf{r}\mathbf{r}^T / N} with identical replication vector \eqn{\mathbf{r}}.
}
\value{
A list containing \code{A_efficiency}, \code{D_efficiency},
  \code{mean_pairwise_var_factor}, \code{is_connected}, \code{C_trt}, and
  \code{eigenvalues}.
}
\examples{
C_bibd <- (7 / 3) * (diag(7) - matrix(1/7, 7, 7))
design_efficiency(C_bibd, reps = rep(3, 7))
}
