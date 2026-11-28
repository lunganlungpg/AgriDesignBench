#' Generate a Latin Square or Replicated Latin Squares Design
#'
#' @description
#' Generates an exact \eqn{t \times t} Latin Square Design (LSD), or an explicit
#' \eqn{m_r \times m_c} grid of independent replicated \eqn{t \times t} Latin
#' squares, sampled uniformly across all isotopy classes via the
#' Jacobson-Matthews Markov chain.
#'
#' @details
#' Strictly enforces the mathematical constraints of a Latin square:
#' \itemize{
#'   \item A single Latin square requires \code{field$nrows == t} and
#'     \code{field$ncols == t}. For example, \eqn{t = 6} treatments on a
#'     \eqn{12 \times 12} grid cannot form a single Latin square; it must either
#'     use \code{n_square_rows = 2, n_square_cols = 2} (replicated Latin squares)
#'     or \code{\link{design_row_column}} (a balanced \eqn{12 \times 12}
#'     Row-Column frequency square).
#'   \item In a single Latin square, every treatment appears exactly once in
#'     every row and once in every column, yielding residual degrees of freedom
#'     \eqn{(t - 1)(t - 2)} (requiring \eqn{t \ge 3} for non-zero error df).
#' }
#'
#' @param field An \code{agri_field} object (must be complete rectangular).
#' @param treatments An \code{agri_treatments} object (or integer \eqn{t \ge 2}).
#' @param n_square_rows Integer number of stacked Latin squares along rows
#'   (default \code{1L}).
#' @param n_square_cols Integer number of tiled Latin squares along columns
#'   (default \code{1L}).
#' @param burn_in Optional Markov chain burn-in steps passed to
#'   \code{\link{jacobson_matthews_ls}}.
#' @param seed Optional integer seed or L'Ecuyer-CMRG RNG vector.
#'
#' @return An S3 object of class \code{"agri_design"} with
#'   \code{design_type = "latin_square"} (when \eqn{m = 1}) or
#'   \code{"replicated_latin_square"} (when \eqn{m > 1}).
#'
#' @references
#' Cochran, W. G., & Cox, G. M. (1957). \emph{Experimental Designs} (2nd ed.).
#' John Wiley & Sons.
#'
#' Jacobson, M. T., & Matthews, P. (1996). Generating uniformly distributed random
#' Latin squares. \emph{Journal of Combinatorial Designs}, 4(6), 405-437.
#'
#' @examples
#' fld6 <- create_field_grid(6, 6)
#' trt6 <- define_treatments(6)
#' lsd_single <- design_latin_square(fld6, trt6, seed = 7)
#'
#' fld12 <- create_field_grid(12, 12)
#' lsd_rep <- design_latin_square(fld12, trt6, n_square_rows = 2, n_square_cols = 2, seed = 7)
#' @export
design_latin_square <- function(field,
                                treatments,
                                n_square_rows = 1L,
                                n_square_cols = 1L,
                                burn_in = NULL,
                                seed = NULL) {
  if (!inherits(field, "agri_field")) {
    stop("`field` must be an `agri_field` object.", call. = FALSE)
  }
  if (!isTRUE(field$is_rectangular)) {
    stop("Latin square design requires a complete rectangular `agri_field`.", call. = FALSE)
  }
  if (!inherits(treatments, "agri_treatments")) {
    treatments <- define_treatments(n_treatments = treatments)
  }
  t_n <- treatments$n_treatments
  m_r <- as.integer(n_square_rows)
  m_c <- as.integer(n_square_cols)
  if (is.na(m_r) || m_r < 1L || is.na(m_c) || m_c < 1L) {
    stop("`n_square_rows` and `n_square_cols` must be positive integers.", call. = FALSE)
  }

  req_r <- m_r * t_n
  req_c <- m_c * t_n
  if (field$nrows != req_r || field$ncols != req_c) {
    stop(sprintf(
      paste0("Latin square infeasibility: %d x %d tiling of order-%d squares requires a %d x %d ",
             "field, but `field` is %d x %d. For non-square or larger grids without tiling, ",
             "use `design_row_column()` or set `n_square_rows` / `n_square_cols` appropriately."),
      m_r, m_c, t_n, req_r, req_c, field$nrows, field$ncols
    ), call. = FALSE)
  }

  n_squares <- m_r * m_c
  if (n_squares == 1L && t_n == 2L) {
    warning("Single 2 x 2 Latin square has 0 residual degrees of freedom in classical ANOVA.",
            call. = FALSE)
  }

  layout <- field$plots
  sq_r <- ((layout$row - 1L) %/% t_n) + 1L
  sq_c <- ((layout$col - 1L) %/% t_n) + 1L
  sq_id <- (sq_r - 1L) * m_c + sq_c
  row_in_sq <- ((layout$row - 1L) %% t_n) + 1L
  col_in_sq <- ((layout$col - 1L) %% t_n) + 1L

  squares <- with_reproducible_seed(seed, {
    lapply(seq_len(n_squares), function(idx) {
      jacobson_matthews_ls(t_n, burn_in = burn_in, seed = NULL)
    })
  })

  trt_idx <- integer(nrow(layout))
  for (p in seq_len(nrow(layout))) {
    trt_idx[p] <- squares[[sq_id[p]]][row_in_sq[p], col_in_sq[p]]
  }

  layout$row_factor <- factor(paste0("R", layout$row), levels = paste0("R", seq_len(field$nrows)))
  layout$col_factor <- factor(paste0("C", layout$col), levels = paste0("C", seq_len(field$ncols)))
  layout$square <- factor(paste0("SQ", sq_id), levels = paste0("SQ", seq_len(n_squares)))
  layout$row_in_square <- factor(paste0("R", row_in_sq), levels = paste0("R", seq_len(t_n)))
  layout$col_in_square <- factor(paste0("C", col_in_sq), levels = paste0("C", seq_len(t_n)))
  layout$trt_idx <- trt_idx
  layout$treatment <- factor(treatments$labels[trt_idx], levels = treatments$labels)

  X_trt <- stats::model.matrix(~ factor(trt_idx, levels = seq_len(t_n)) - 1)
  if (n_squares == 1L) {
    X_nuis <- stats::model.matrix(~ layout$row_factor + layout$col_factor)
    dtype <- "latin_square"
    df_res <- (t_n - 1L) * (t_n - 2L)
  } else {
    X_nuis <- stats::model.matrix(~ layout$square + layout$square:layout$row_in_square +
                                    layout$square:layout$col_in_square)
    dtype <- "replicated_latin_square"
    df_res <- nrow(layout) - ncol(X_nuis) - (t_n - 1L)
  }

  C_trt <- compute_reduced_info_matrix(X_trt, X_nuis)
  reps_vec <- rep(n_squares * t_n, t_n)
  eff <- design_efficiency(C_trt, reps = reps_vec)

  new_agri_design(
    design_type = dtype,
    field = field,
    treatments = treatments,
    layout = layout,
    replication = reps_vec,
    efficiency = eff,
    metadata = list(
      seed = seed,
      n_squares = n_squares,
      n_square_rows = m_r,
      n_square_cols = m_c,
      residual_df_complete = df_res
    )
  )
}
