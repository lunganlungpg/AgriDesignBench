% Generated cleanly by scripts/generate_rd.R
\name{design_spatial_optimal}
\alias{design_spatial_optimal}
\title{Generate a Spatially Optimized Treatment Allocation with Randomization Safeguards}
\usage{
design_spatial_optimal(field, treatments, reps = NULL,
        cor_model = c("ar1xar1", "exp", "gaus", "independent"),
        cor_params = list(rho_row = 0.6, rho_col = 0.6, nugget = 0.1),
        nuisance_terms = c("intercept", "row_col", "linear_trend"),
        safeguard_mode = c("epsilon_pool", "deterministic"), epsilon = 0.02,
        n_starts = 10L, max_iter = 1500L, precomputed_pool = NULL, seed = NULL)
}
\arguments{
\item{field}{An \code{agri_field} object.}
\item{treatments}{An \code{agri_treatments} object or integer \eqn{t \ge 2}.}
\item{reps}{Optional replication vector of length \eqn{t} (defaults to equal replication).}
\item{cor_model}{Working spatial correlation model: \code{"ar1xar1"} (default), \code{"exp"}, \code{"gaus"}, or \code{"independent"}.}
\item{cor_params}{List of working correlation parameters (e.g., \code{list(rho_row = 0.6, rho_col = 0.6, nugget = 0.1)}).}
\item{nuisance_terms}{Fixed nuisance model projected out during optimization: \code{"intercept"} (default), \code{"row_col"} (rows and columns fixed), or \code{"linear_trend"} (intercept + linear spatial coordinates).}
\item{safeguard_mode}{Randomization mode: \code{"epsilon_pool"} (default, randomization-safeguarded) or \code{"deterministic"}.}
\item{epsilon}{Relative optimality tolerance for \code{"epsilon_pool"} (default \code{0.02}, i.e., within 2\% of best found \eqn{\Phi_A^*}).}
\item{n_starts}{Number of independent simulated annealing trajectories (default \code{10L}).}
\item{max_iter}{Swap iterations per annealing trajectory (default \code{1500L}).}
\item{precomputed_pool}{Optional list returned by \code{attr(opt_design, "epsilon_pool")} or a previously computed \code{design_spatial_optimal()} object; when supplied, samples a spatial partition uniformly from the stored \eqn{\epsilon}-optimal pool (with grid symmetry flips and uniform treatment-label permutation) in \eqn{O(N)} time for fast Monte Carlo benchmarking.}
\item{seed}{Optional integer seed or L'Ecuyer-CMRG RNG vector.}
}
\description{
Optimizes a treatment allocation on an \code{agri_field} to minimize the
average pairwise GLS contrast variance \eqn{\Phi_A(D; V_0)} under a working
spatial correlation structure \eqn{V_0}, while providing explicit
randomization safeguards against deterministic layout lock-in and model
misspecification.
}
\details{
Let \eqn{Q_w = V_0^{-1} - V_0^{-1} X_0 (X_0^T V_0^{-1} X_0)^- X_0^T V_0^{-1}}
denote the nuisance-projected precision matrix. For any design matrix
\eqn{X_\tau(D)}, the generalized treatment information matrix is
\eqn{C_{\mathrm{GLS}}(D) = X_\tau(D)^T Q_w X_\tau(D)}, and the A-optimality
criterion is
\deqn{\Phi_A(D; V_0) = \frac{2}{t - 1} \sum_{k=2}^t \lambda_k\!\left(C_{\mathrm{GLS}}(D)\right)^{-1}.}
Because a purely deterministic optimum restricts randomization support to
treatment-label permutations (\eqn{t!}), \code{safeguard_mode = "epsilon_pool"}
(default) runs multi-start simulated annealing, collects distinct spatial
partitions within relative tolerance \eqn{(1 + \epsilon)\Phi_A^*}, draws
uniformly from that near-optimal pool, applies symmetry-preserving grid flips,
and permutes treatment labels uniformly.
}
\value{
An S3 object of class \code{"agri_design"} with
  \code{design_type = "spatial_optimal"}.
}
\references{
Martin, R. J. (1986). On the design of experiments under spatial correlation.
\emph{Biometrika}, 73(2), 247-277.

Butler, D. G., Smith, A. B., & Cullis, B. R. (2014). On the design of field
experiments with correlated treatment effects. \emph{Journal of Agricultural,
Biological, and Environmental Statistics}, 19(4), 539-555.
}
\examples{
fld <- create_field_grid(6, 6)
d_opt <- design_spatial_optimal(fld, 6, n_starts = 4, max_iter = 400, seed = 42)
print(d_opt)
}
