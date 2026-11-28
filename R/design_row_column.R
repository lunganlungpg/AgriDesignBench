#' Generate a Row-Column Experimental Design
#'
#' @description
#' Generates a connected Row-Column Design (RCD) for \eqn{t} treatments on an
#' \eqn{R \times C} rectangular field, strictly distinct from a \eqn{t \times t}
#' Latin square when \eqn{R \ne t} or \eqn{C \ne t}.
#'
#' @details
#' Supports two mathematically distinct regimes:
#' \enumerate{
#'   \item \strong{Balanced Frequency Square (F-square):} When \eqn{t \mid R},
#'     \eqn{t \mid C}, and equal replication is requested, constructs an exact
#'     orthogonal F-square \eqn{F(R, C; t)} where every treatment occurs
#'     \eqn{C/t} times in each row and \eqn{R/t} times in each column
#'     (\eqn{E_A = E_D = 1}), then applies randomized \eqn{2 \times 2}
#'     symbol-interchange moves plus independent permutations of all rows,
#'     columns, and treatment symbols.
#'   \item \strong{General / Incomplete Row-Column (Youden-type):} When \eqn{R}
#'     or \eqn{C} is not divisible by \eqn{t} (e.g., \eqn{R < t} or \eqn{C < t}),
#'     constructs a row- and column-near-balanced starting layout and runs
#'     randomized coordinate-exchange optimization to maximize canonical
#'     A-efficiency \eqn{E_A} while strictly verifying connectedness
#'     (\eqn{\text{rank}(C_{\mathrm{trt}}) = t - 1}) and positive residual df
#'     (\eqn{(R - 1)(C - 1) - (t - 1) \ge 1}).
#' }
#'
#' @param field An \code{agri_field} object (must be complete rectangular with
#'   \code{nrows >= 2} and \code{ncols >= 2}).
#' @param treatments An \code{agri_treatments} object (or integer \eqn{t \ge 2}).
#' @param reps Optional integer replication vector of length \eqn{t}. When
#'   \code{NULL}, uses equal replication if \eqn{t \mid N}, or near-equal
#'   replication \eqn{\lfloor N/t \rfloor, \lceil N/t \rceil}.
#' @param n_iter Integer number of pairwise swap iterations for general
#'   row-column optimization (default \code{1500L}) or F-square mixing.
#' @param seed Optional integer seed or L'Ecuyer-CMRG RNG vector.
#'
#' @return An S3 object of class \code{"agri_design"} with
#'   \code{design_type = "row_column"}.
#'
#' @references
#' John, J. A., & Williams, E. R. (1995). \emph{Cyclic and Computer Generated
#' Designs} (2nd ed.). Chapman & Hall.
#'
#' @examples
#' fld12 <- create_field_grid(12, 12)
#' d_fsq <- design_row_column(fld12, 6, seed = 42)
#' print(d_fsq)
#'
#' fld4x6 <- create_field_grid(4, 6)
#' d_youden <- design_row_column(fld4x6, 6, seed = 42)
#' print(d_youden)
#' @export
design_row_column <- function(field,
                              treatments,
                              reps = NULL,
                              n_iter = 1500L,
                              seed = NULL) {
  if (!inherits(field, "agri_field")) {
    stop("`field` must be an `agri_field` object.", call. = FALSE)
  }
  if (!isTRUE(field$is_rectangular)) {
    stop("Row-column design requires a complete rectangular `agri_field`.", call. = FALSE)
  }
  if (!inherits(treatments, "agri_treatments")) {
    treatments <- define_treatments(n_treatments = treatments)
  }
  R <- field$nrows
  C <- field$ncols
  N <- field$n_plots
  t_n <- treatments$n_treatments

  if (R < 2L || C < 2L) {
    stop("Row-column design requires nrows >= 2 and ncols >= 2.", call. = FALSE)
  }
  df_res <- (R - 1L) * (C - 1L) - (t_n - 1L)
  if (df_res < 1L) {
    stop(sprintf(
      "Infeasible row-column design: (R-1)*(C-1) - (t-1) = %d <= 0 residual df for %dx%d with t=%d.",
      df_res, R, C, t_n
    ), call. = FALSE)
  }

  if (is.null(reps)) {
    if (N %% t_n == 0L) {
      reps_vec <- rep(as.integer(N %/% t_n), t_n)
    } else {
      base_r <- as.integer(N %/% t_n)
      rem <- as.integer(N %% t_n)
      reps_vec <- c(rep(base_r + 1L, rem), rep(base_r, t_n - rem))
    }
  } else {
    reps_vec <- validate_replication(t_n, N, reps = reps)
  }

  is_fsquare_feasible <- (R %% t_n == 0L) && (C %% t_n == 0L) && (length(unique(reps_vec)) == 1L)

  mat <- with_reproducible_seed(seed, {
    if (is_fsquare_feasible) {
      # Construct exact F-square by tiling independent Jacobson-Matthews squares
      a <- R %/% t_n
      b <- C %/% t_n
      M <- matrix(0L, nrow = R, ncol = C)
      for (ir in seq_len(a)) {
        for (ic in seq_len(b)) {
          sq <- jacobson_matthews_ls(t_n, burn_in = max(80L, 3L * t_n^3))
          r_rng <- ((ir - 1L) * t_n + 1L):(ir * t_n)
          c_rng <- ((ic - 1L) * t_n + 1L):(ic * t_n)
          M[r_rng, c_rng] <- sq
        }
      }
      # Random 2x2 F-square switching moves across the full grid
      if (n_iter > 0L) {
        r1s <- sample.int(R, n_iter, replace = TRUE)
        r2s <- sample.int(R, n_iter, replace = TRUE)
        c1s <- sample.int(C, n_iter, replace = TRUE)
        c2s <- sample.int(C, n_iter, replace = TRUE)
        for (it in seq_len(n_iter)) {
          r1 <- r1s[it]
          r2 <- r2s[it]
          c1 <- c1s[it]
          c2 <- c2s[it]
          if (r1 != r2 && c1 != c2) {
            u <- M[r1, c1]
            v <- M[r1, c2]
            if (u != v && M[r2, c2] == u && M[r2, c1] == v) {
              M[r1, c1] <- v
              M[r2, c2] <- v
              M[r1, c2] <- u
              M[r2, c1] <- u
            }
          }
        }
      }
      # Permute all R rows, C columns, and t symbols
      M <- matrix(sample.int(t_n)[M[sample.int(R), sample.int(C)]], nrow = R, ncol = C)
      M
    } else {
      # General Row-Column optimizer preserving near-balanced row & col counts
      # Initial systematic Latin-shifted allocation respecting exact `reps_vec`
      trt_pool <- rep(seq_len(t_n), times = reps_vec)
      # Assign along snake/diagonal order so treatments distribute across rows and cols
      M <- matrix(0L, nrow = R, ncol = C)
      idx_order <- order(((row(M) - 1L) + (col(M) - 1L)) %% max(R, C), row(M), col(M))
      M[idx_order] <- trt_pool

      # Target balance penalty + A-efficiency objective
      eval_rc_obj <- function(M_cur) {
        n_row <- matrix(0L, nrow = R, ncol = t_n)
        n_col <- matrix(0L, nrow = C, ncol = t_n)
        for (i in seq_len(R)) n_row[i, ] <- tabulate(M_cur[i, ], nbins = t_n)
        for (j in seq_len(C)) n_col[j, ] <- tabulate(M_cur[, j], nbins = t_n)

        # Row/col balance discrepancy from ideal marginal counts
        row_pen <- sum((n_row - C / t_n)^2)
        col_pen <- sum((n_col - R / t_n)^2)

        # Information matrix C_trt via exact row/col projection:
        # Since rows and cols are orthogonal on complete R x C grid:
        # C_trt = diag(r) - (1/C) N_row^T N_row - (1/R) N_col^T N_col + (1/N) r r^T
        C_trt <- diag(reps_vec, t_n, t_n) -
          crossprod(n_row) / C -
          crossprod(n_col) / R +
          tcrossprod(reps_vec) / N
        C_trt <- 0.5 * (C_trt + t(C_trt))
        ev <- sort(eigen(C_trt, symmetric = TRUE, only.values = TRUE)$values)[-1L]
        if (any(ev <= 1e-8)) {
          return(list(score = 1e6 + row_pen + col_pen, connected = FALSE))
        }
        avg_var <- sum(1 / ev)
        list(score = row_pen * 10 + col_pen * 10 + avg_var, connected = TRUE)
      }

      cur <- eval_rc_obj(M)
      best_M <- M
      best_score <- cur$score
      n_swaps <- max(500L, as.integer(n_iter))
      for (it in seq_len(n_swaps)) {
        p1 <- sample.int(N, 1L)
        p2 <- sample.int(N, 1L)
        if (p1 == p2 || M[p1] == M[p2]) next
        M_try <- M
        tmp <- M_try[p1]
        M_try[p1] <- M_try[p2]
        M_try[p2] <- tmp
        cand <- eval_rc_obj(M_try)
        if (cand$score <= cur$score + 1e-12) {
          M <- M_try
          cur <- cand
          if (cand$score < best_score) {
            best_score <- cand$score
            best_M <- M
          }
        }
      }
      matrix(sample.int(t_n)[best_M[sample.int(R), sample.int(C)]], nrow = R, ncol = C)
    }
  })

  layout <- field$plots
  trt_idx <- mat[cbind(layout$row, layout$col)]
  layout$row_factor <- factor(paste0("R", layout$row), levels = paste0("R", seq_len(R)))
  layout$col_factor <- factor(paste0("C", layout$col), levels = paste0("C", seq_len(C)))
  layout$trt_idx <- trt_idx
  layout$treatment <- factor(treatments$labels[trt_idx], levels = treatments$labels)

  X_trt <- stats::model.matrix(~ factor(trt_idx, levels = seq_len(t_n)) - 1)
  X_nuis <- stats::model.matrix(~ layout$row_factor + layout$col_factor)
  C_trt <- compute_reduced_info_matrix(X_trt, X_nuis)
  eff <- design_efficiency(C_trt, reps = reps_vec)

  if (!isTRUE(eff$is_connected)) {
    stop("Failed to construct a connected row-column design for the given dimensions.",
         call. = FALSE)
  }

  new_agri_design(
    design_type = "row_column",
    field = field,
    treatments = treatments,
    layout = layout,
    replication = reps_vec,
    efficiency = eff,
    metadata = list(
      seed = seed,
      is_f_square = is_fsquare_feasible,
      residual_df_complete = df_res
    )
  )
}
