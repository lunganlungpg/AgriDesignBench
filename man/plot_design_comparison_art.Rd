% Generated cleanly by scripts/generate_rd.R
\name{plot_design_comparison_art}
\alias{plot_design_comparison_art}
\title{Multi-Panel Geometric Design Comparison Art Collage}
\usage{
plot_design_comparison_art(designs, titles = NULL, show_shapes = TRUE)
}
\arguments{
\item{designs}{A non-empty list of \code{agri_design} objects.}
\item{titles}{Optional character vector of panel titles matching \code{designs}.}
\item{show_shapes}{Logical; draw geometric treatment shapes (default \code{TRUE}).}
}
\description{
Arranges multiple \code{agri_design} layouts side-by-side to visually teach
randomization restrictions, block shapes, and spatial balance.
}
\value{
Invisibly returns \code{designs}.
}
\examples{
fld <- create_field_grid(6, 6)
trt <- define_treatments(6)
d1 <- design_crd(fld, trt, seed = 1)
d2 <- design_rcbd(fld, trt, orientation = "compact", seed = 2)
d3 <- design_latin_square(fld, trt, seed = 3)
plot_design_comparison_art(list(CRD = d1, RCBD = d2, LatinSquare = d3))
}
