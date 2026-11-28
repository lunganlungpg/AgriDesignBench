% Generated cleanly by scripts/generate_rd.R
\name{build_covariance_matrix}
\alias{build_covariance_matrix}
\title{Build a Validated Spatial Error Covariance Specification}
\usage{
build_covariance_matrix(field,
        error_type = c("independent", "ar1_row", "ar1_col", "ar1xar1", "exp", 
        "gaus", "anisotropic", "nonstationary"),sigma2 = 1, nugget = 0,
        params = list(), plot_sd = NULL)
}
\arguments{
\item{field}{An \code{agri_field} object.}
\item{error_type}{Character name of covariance structure.}
\item{sigma2}{Positive scalar marginal variance (ignored if \code{plot_sd} is supplied explicitly; default \code{1.0}).}
\item{nugget}{Nugget variance fraction \eqn{\psi \in [0, 1)} (default \code{0.0}).}
\item{params}{Named list of covariance parameters (e.g., \code{rho_row}, \code{rho_col}, \code{range}, \code{range_major}, \code{range_minor}, \code{angle}, \code{kernel}, \code{ns_grad}, \code{hetero_strength}).}
\item{plot_sd}{Optional positive numeric vector of length \code{field$n_plots} specifying plot-specific marginal standard deviations (heteroscedasticity).}
}
\description{
Constructs and validates an \eqn{N \times N} spatial covariance matrix
\eqn{\Sigma} for an \code{agri_field} across eight parameterized error
structures, supporting physical plot spacing, nugget effects, and
plot-level heteroscedasticity.
}
\details{
Stationary correlation matrices are strictly parameterized with unit diagonal:
\deqn{\Sigma = D_{\sigma} \big[(1 - \psi) R(\theta) + \psi I_N\big] D_{\sigma},}
where \eqn{\psi \in [0, 1)} is the nugget variance ratio and
\eqn{D_\sigma = \mathrm{diag}(\sigma_1, \dots, \sigma_N)} (\eqn{\sigma_p = \sqrt{\sigma^2}}
under homoscedasticity). Supported error structures:
\itemize{
  \item \code{"independent"}: i.i.d. diagonal covariance \eqn{R = I_N}.
  \item \code{"ar1_row"}: AR(1) correlation along columns within each row,
    \eqn{R_{ab} = \mathbf{1}(r_a = r_b)\,\rho_{\mathrm{col}}^{|c_a - c_b|}}.
  \item \code{"ar1_col"}: AR(1) correlation along rows within each column,
    \eqn{R_{ab} = \mathbf{1}(c_a = c_b)\,\rho_{\mathrm{row}}^{|r_a - r_b|}}.
  \item \code{"ar1xar1"}: separable row-column AR(1),
    \eqn{R_{ab} = \rho_{\mathrm{row}}^{|r_a - r_b|} \rho_{\mathrm{col}}^{|c_a - c_b|}}.
  \item \code{"exp"}: isotropic exponential \eqn{\exp(-d_{ab} / \phi)}.
  \item \code{"gaus"}: isotropic Gaussian \eqn{\exp(-(d_{ab} / \phi)^2)}.
  \item \code{"anisotropic"}: geometric anisotropic exponential/Gaussian via
    rotation \eqn{Q(\theta)} and major/minor ranges \eqn{(\phi_1, \phi_2)}.
  \item \code{"nonstationary"}: guaranteed positive-definite Paciorek & Schervish
    (2006) nonstationary kernel with spatially varying local anisotropy tensors
    \eqn{\Sigma_{\mathrm{loc}}(\mathbf{s}_p)} and optional spatially varying
    plot standard deviations.
}
}
\value{
An S3 object of class \code{"agri_cov"} containing \code{Sigma},
  \code{R_corr}, \code{cholesky_upper} (\eqn{U^T U = \Sigma}), \code{validation},
  \code{error_type}, \code{sigma2}, \code{nugget}, \code{plot_sd}, and \code{params}.
}
\references{
Gilmour, A. R., Cullis, B. R., & Verbyla, A. P. (1997). Accounting for natural
and extraneous variation in the analysis of field experiments. \emph{Journal
of Agricultural, Biological, and Environmental Statistics}, 2(3), 269-293.

Paciorek, C. J., & Schervish, M. J. (2006). Spatial modelling using a new class
of nonstationary covariance functions. \emph{Environmetrics}, 17(5), 483-506.
}
\examples{
fld <- create_field_grid(6, 6)
cov_ar <- build_covariance_matrix(fld, "ar1xar1", sigma2 = 1, nugget = 0.2,
                                  params = list(rho_row = 0.7, rho_col = 0.5))
dim(cov_ar$Sigma)
}
