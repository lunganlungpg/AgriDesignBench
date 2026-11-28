% Generated cleanly by scripts/generate_rd.R
\name{check_model_compatibility}
\alias{check_model_compatibility}
\title{Check Design and Analysis-Model Compatibility}
\usage{
check_model_compatibility(design_type, model_type = "auto",
        allow_misspecified = FALSE)
}
\arguments{
\item{design_type}{Design type character string (e.g. \code{"crd"}, \code{"rcbd"}, \code{"latin_square"}, \code{"replicated_latin_square"}, \code{"row_column"}, \code{"bibd"}, \code{"alpha_lattice"}, \code{"spatial_optimal"}).}
\item{model_type}{Model family character string (or \code{"auto"}).}
\item{allow_misspecified}{Logical; if \code{TRUE}, allows structurally possible but randomization-misspecified models (e.g., fitting \code{lm_crd} to an RCBD). Structurally absent strata (e.g., fitting \code{lm_rcbd} to a CRD without blocks) are always rejected.}
}
\description{
Enforces valid pairing between experimental designs and statistical models,
separating structural/invalid pairings from intentional model misspecification
studies.
}
\value{
A list with \code{is_compatible}, \code{resolved_model},
  \code{classification} (\code{"primary"}, \code{"valid"},
  \code{"misspecified"}, or \code{"invalid"}), and \code{reason}.
}
\examples{
check_model_compatibility("rcbd", "auto")
check_model_compatibility("rcbd", "lm_crd", allow_misspecified = TRUE)
}
