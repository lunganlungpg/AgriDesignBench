% Generated cleanly by scripts/generate_rd.R
\name{simulate_missing_plots}
\alias{simulate_missing_plots}
\title{Simulate Missing Experimental Units and Crop Failures}
\usage{
simulate_missing_plots(field, prop_miss = 0,
        mechanism = c("MCAR", "MAR_spatial", "MNAR_threshold"), y_latent = NULL,
        params = list(), seed = NULL)
}
\arguments{
\item{field}{An \code{agri_field} object.}
\item{prop_miss}{Target missingness proportion in \eqn{[0, 0.5]}.}
\item{mechanism}{Missingness mechanism: \code{"MCAR"}, \code{"MAR_spatial"}, or \code{"MNAR_threshold"}.}
\item{y_latent}{Optional numeric vector of length \code{field$n_plots} required when \code{mechanism = "MNAR_threshold"}.}
\item{params}{Optional list of mechanism-specific parameters: \itemize{ \item \code{exact_count}: logical (default \code{TRUE}) for MCAR fixed count vs Bernoulli. \item \code{epicenter}: length-2 \code{(x, y)} for \code{"MAR_spatial"}. \item \code{radius_scale}: spatial decay scale for \code{"MAR_spatial"}. \item \code{direction}: \code{"low"} (default, crop failure) or \code{"high"} for MNAR. }}
\item{seed}{Optional integer seed (restores global RNG state on exit).}
}
\description{
Generates missing-plot masks under Missing Completely at Random (MCAR),
spatially clustered Missing at Random (MAR_spatial), or yield-dependent
Missing Not at Random (MNAR_threshold) mechanisms.
}
\value{
A list with logical vector \code{is_missing}, integer \code{n_missing},
  realized proportion \code{prop_realized}, and \code{mechanism}.
}
\examples{
fld <- create_field_grid(6, 6)
miss <- simulate_missing_plots(fld, prop_miss = 0.1, mechanism = "MCAR", seed = 42)
miss$n_missing
}
