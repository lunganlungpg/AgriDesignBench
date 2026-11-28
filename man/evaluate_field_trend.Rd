% Generated cleanly by scripts/generate_rd.R
\name{evaluate_field_trend}
\alias{evaluate_field_trend}
\title{Evaluate Spatial Field Fertility Trends}
\usage{
evaluate_field_trend(field,
        trend_type = c("homogeneous", "linear", "quadratic", "sinusoidal", 
        "hotspot", "step"),params = list(), center = TRUE)
}
\arguments{
\item{field}{An \code{agri_field} object.}
\item{trend_type}{Character string naming the fertility surface family.}
\item{params}{Named list of parameters for the chosen \code{trend_type}.}
\item{center}{Logical; if \code{TRUE} (default), centers the resulting trend vector to zero mean over active plots.}
}
\description{
Computes deterministic or parameterized spatial fertility surfaces
\eqn{f(x_p, y_p)} across active plots of an \code{agri_field} object.
}
\details{
Supported trend surfaces (using normalized coordinates
\eqn{\tilde{x}_p, \tilde{y}_p \in [-1, 1]} and physical coordinates
\eqn{x_p, y_p}):
\itemize{
  \item \code{"homogeneous"}: \eqn{f = 0}.
  \item \code{"linear"}: \eqn{\beta_r \tilde{x}_p + \beta_c \tilde{y}_p}
    (default \code{beta_row = 1, beta_col = 0}).
  \item \code{"quadratic"}: \eqn{\beta_r \tilde{x}_p + \beta_c \tilde{y}_p +
    \gamma_{rr}\tilde{x}_p^2 + \gamma_{cc}\tilde{y}_p^2 + \gamma_{rc}\tilde{x}_p\tilde{y}_p}.
  \item \code{"sinusoidal"}: \eqn{A \sin(\omega_r \pi \tilde{x}_p + \omega_c \pi \tilde{y}_p + \phi_0)}.
  \item \code{"hotspot"}: mixture of Gaussian fertility patches
    \eqn{\sum_h w_h \exp(-\{(x_p - x_{0h})^2 + (y_p - y_{0h})^2\} / (2 s_h^2))}.
  \item \code{"step"}: abrupt zone discontinuity
    \eqn{\delta \cdot \mathbf{1}(\tilde{x}_p > c_0)} (or along column axis).
}
When \code{center = TRUE} (default), the vector is mean-centered across active
plots so \eqn{\sum_{p=1}^N f_p = 0}, maintaining strict identifiability of the
overall mean \eqn{\mu}.
}
\value{
Numeric vector of length \code{field$n_plots}.
}
\examples{
fld <- create_field_grid(6, 6)
tr <- evaluate_field_trend(fld, "linear", list(beta_row = 2.0, beta_col = 0.5))
mean(tr)
}
