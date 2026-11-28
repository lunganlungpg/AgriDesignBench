% Generated cleanly by scripts/generate_rd.R
\name{plot_field_layout}
\alias{plot_field_layout}
\alias{plot.agri_design}
\title{Plot Agricultural Field Trial Layout with Blocking Geometry and Plot Shapes}
\usage{
plot_field_layout(x, show_blocks = TRUE, show_labels = TRUE, show_shapes = TRUE,
        palette = NULL, main = NULL, ...)

\method{plot}{agri_design}(x, ...)
}
\arguments{
\item{x}{An \code{agri_design} or \code{agri_trial_data} object.}
\item{show_blocks}{Logical; draw stratum boundaries for blocks, replicates, or squares when present (default \code{TRUE}).}
\item{show_labels}{Logical; print concise treatment labels on plots (default \code{TRUE}).}
\item{show_shapes}{Logical; draw distinct geometric shapes per treatment for color-blind-friendly visual interpretation (default \code{TRUE}).}
\item{palette}{Optional character vector of hex colors of length \code{t}.}
\item{main}{Optional plot title.}
\item{\dots}{Additional arguments reserved for S3 compatibility.}
}
\description{
Renders a geometric field map for an \code{agri_design} or
\code{agri_trial_data} object, displaying each plot's treatment color, distinct
treatment shape glyph, contiguous blocking/replicate borders, and any
missing experimental units.
}
\value{
Invisibly returns \code{x}.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6)
des <- design_latin_square(fld, trt, seed = 42)
plot_field_layout(des)
}
