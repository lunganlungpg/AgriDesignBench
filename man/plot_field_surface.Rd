% Generated cleanly by scripts/generate_rd.R
\name{plot_field_surface}
\alias{plot_field_surface}
\alias{plot.agri_trial_data}
\title{Plot 2D Spatial Surface Heatmaps (Yield, Trend, Error, Residuals, Missingness)}
\usage{
plot_field_surface(x, layer = c("y", "trend", "error", "residual", "missing"),
        model_fit = NULL, show_contours = TRUE, show_labels = FALSE, main = NULL,
        ...)

\method{plot}{agri_trial_data}(x, which = c("layout", "surface"), ...)
}
\arguments{
\item{x}{An \code{agri_trial_data} object (or \code{agri_fit} when \code{layer = "residual"}).}
\item{layer}{Character string: \code{"y"} (observed response), \code{"trend"} (fertility trend \eqn{f(x,y)}), \code{"error"} (simulated error \eqn{\varepsilon}), \code{"residual"} (model raw residuals), or \code{"missing"} (missingness indicator).}
\item{model_fit}{Optional \code{agri_fit} object when plotting \code{layer = "residual"} from an \code{agri_trial_data} input.}
\item{show_contours}{Logical; overlay contour isolines for continuous layers (default \code{TRUE}).}
\item{show_labels}{Logical; print rounded numeric cell values (default \code{FALSE}).}
\item{main}{Optional plot title.}
\item{\dots}{Additional arguments reserved for S3 compatibility.}
\item{which}{Display type for \code{agri_trial_data}: \code{"layout"} or \code{"surface"}.}
}
\description{
Visualizes spatial layers on the agricultural field grid using continuous
color heatmaps, optional contour lines, and missing-plot markers.
}
\value{
Invisibly returns \code{x}.
}
\examples{
fld <- create_field_grid(8, 8)
des <- design_rcbd(fld, 4, orientation = "compact", seed = 1)
td <- simulate_trial_data(des, trend_type = "hotspot",
                          error_type = "ar1xar1",
                          error_params = list(rho_row = 0.7, rho_col = 0.6),
                          seed = 2)
plot_field_surface(td, layer = "trend")
}
