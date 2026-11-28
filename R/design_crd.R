#' Generate a Completely Randomized Design (CRD)
#'
#' @description
#' Allocates \eqn{t} treatments to \eqn{N} active plots of an \code{agri_field}
#' completely at random with uniform probability over all
#' \eqn{N! / \prod_{k=1}^t r_k!} admissible assignments.
#'
#' @details
#' A CRD imposes no blocking restrictions and requires only \eqn{\sum_{k=1}^t r_k = N}
#' with \eqn{r_k \ge 1} (or \eqn{N > t} for positive error degrees of freedom in
#' classical ANOVA). When \code{reps = NULL}, equal replication \eqn{r = N / t}
#' is enforced.
#'
#' @param field An \code{agri_field} object.
#' @param treatments An \code{agri_treatments} object (or integer \eqn{t \ge 2}).
#' @param reps Optional positive integer replication vector of length \eqn{t}.
#'   Defaults to equal replication \code{field$n_plots / t}.
#' @param seed Optional integer seed or L'Ecuyer-CMRG RNG vector.
#'
#' @return An S3 object of class \code{"agri_design"} with \code{design_type = "crd"}.
#'
#' @references
#' Cochran, W. G., & Cox, G. M. (1957). \emph{Experimental Designs} (2nd ed.).
#' John Wiley & Sons.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6)
#' d_crd <- design_crd(fld, trt, seed = 101)
#' print(d_crd)
#' @export
design_crd <- function(field, treatments, reps = NULL, seed = NULL) {
  if (!inherits(field, "agri_field")) {
    stop("`field` must be an `agri_field` object.", call. = FALSE)
  }
  if (!inherits(treatments, "agri_treatments")) {
    treatments <- define_treatments(n_treatments = treatments)
  }
  t_n <- treatments$n_treatments
  n <- field$n_plots
  reps_vec <- validate_replication(t_n, n, reps = reps)

  if (n <= t_n) {
    warning("Total plots N <= number of treatments t; residual degrees of freedom <= 0.",
            call. = FALSE)
  }

  trt_pool <- rep(seq_len(t_n), times = reps_vec)
  perm <- randomize_permutation(n, seed = seed)
  trt_idx <- trt_pool[perm]

  layout <- field$plots
  layout$trt_idx <- trt_idx
  layout$treatment <- factor(treatments$labels[trt_idx], levels = treatments$labels)

  X_trt <- stats::model.matrix(~ factor(trt_idx, levels = seq_len(t_n)) - 1)
  X_nuis <- matrix(1, nrow = n, ncol = 1L)
  C_trt <- compute_reduced_info_matrix(X_trt, X_nuis)
  eff <- design_efficiency(C_trt, reps = reps_vec)

  new_agri_design(
    design_type = "crd",
    field = field,
    treatments = treatments,
    layout = layout,
    replication = reps_vec,
    efficiency = eff,
    metadata = list(
      seed = seed,
      randomization_unit = "plot",
      residual_df_complete = n - t_n
    )
  )
}
