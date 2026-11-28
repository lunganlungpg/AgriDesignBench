% Generated cleanly by scripts/generate_rd.R
\name{plot_covariance_heatmap}
\alias{plot_covariance_heatmap}
\alias{plot.agri_cov}
\title{Plot Spatial Correlation Matrix Heatmap or Distance-Decay Curve}
\usage{
plot_covariance_heatmap(x, type = c("correlation", "variogram"), field = NULL,
        main = NULL, ...)

\method{plot}{agri_cov}(x, ...)
}
\arguments{
\item{x}{An \code{agri_cov} or \code{agri_trial_data} object.}
\item{type}{Character string: \code{"correlation"} (matrix heatmap) or \code{"variogram"} (correlation vs Euclidean plot separation).}
\item{field}{Optional \code{agri_field} required when \code{x} is an \code{agri_cov} object and \code{type = "variogram"}.}
\item{main}{Optional plot title.}
\item{\dots}{Additional arguments reserved for S3 compatibility.}
}
\description{
Visualizes either the \eqn{N \times N} spatial correlation matrix or the
empirical correlation-vs-distance decay profile from an \code{agri_cov}
object (or \code{agri_trial_data}).
}
\value{
Invisibly returns \code{x}.
}
\examples{
fld <- create_field_grid(6, 6)
cv <- build_covariance_matrix(fld, "ar1xar1", nugget = 0.2,
                              params = list(rho_row = 0.8, rho_col = 0.6))
plot_covariance_heatmap(cv, type = "correlation")
plot_covariance_heatmap(cv, type = "variogram", field = fld)
}
