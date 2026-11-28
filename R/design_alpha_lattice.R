#' Generate an Alpha-Lattice Resolvable Incomplete Block Design
#'
#' @description
#' Generates a resolvable alpha-lattice design (Patterson & Williams, 1976) for
#' \eqn{v = s \cdot k} treatments in \eqn{r} complete replicates, each
#' partitioned into \eqn{s} contiguous incomplete blocks of size \eqn{k}.
#'
#' @details
#' For balanced equal-block-size alpha-designs, \eqn{v} must factor as
#' \eqn{v = s \cdot k} with \eqn{s \ge 2} and \eqn{k \ge 2} (prime \eqn{v}
#' cannot be factored into equal incomplete blocks). A \eqn{k \times r}
#' generating array \eqn{\mathbf{A}} over \eqn{\mathbb{Z}_s} constructs
#' incomplete blocks per replicate via cyclic shifts; the algorithm selects a
#' generating array achieving \eqn{\alpha(0, 1)} concurrence when feasible
#' (or minimal pairwise concurrence variance \eqn{\alpha(0, 1, 2)} otherwise),
#' strictly verifies resolvability and connectedness, and tiles replicates and
#' blocks onto contiguous rectangular regions of \code{field}.
#'
#' @param treatments An \code{agri_treatments} object or integer \eqn{v \ge 4}.
#' @param k Integer block size (\eqn{2 \le k < v}, must divide \eqn{v}).
#' @param r Integer number of complete replicates (\eqn{r \ge 2}).
#' @param field Optional complete rectangular \code{agri_field} of size
#'   \eqn{r \cdot v}. When \code{NULL}, defaults to an \eqn{(r \cdot s) \times k}
#'   grid (one incomplete block per row, contiguous \eqn{s}-row replicates).
#' @param rep_rows Optional replicate height in field rows.
#' @param rep_cols Optional replicate width in field columns.
#' @param block_rows Optional incomplete-block height inside each replicate.
#' @param block_cols Optional incomplete-block width inside each replicate.
#' @param seed Optional integer seed or L'Ecuyer-CMRG RNG vector.
#'
#' @return An S3 object of class \code{"agri_design"} with
#'   \code{design_type = "alpha_lattice"}.
#'
#' @references
#' Patterson, H. D., & Williams, E. R. (1976). A new class of resolvable
#' incomplete block designs. \emph{Biometrika}, 63(1), 83-92.
#'
#' @examples
#' d_alpha <- design_alpha_lattice(treatments = 12, k = 3, r = 3, seed = 15)
#' print(d_alpha)
#' @export
design_alpha_lattice <- function(treatments,
                                 k,
                                 r,
                                 field = NULL,
                                 rep_rows = NULL,
                                 rep_cols = NULL,
                                 block_rows = NULL,
                                 block_cols = NULL,
                                 seed = NULL) {
  if (!inherits(treatments, "agri_treatments")) {
    treatments <- define_treatments(n_treatments = treatments)
  }
  v <- treatments$n_treatments
  if (!is.numeric(k) || length(k) != 1L || k != floor(k) || k < 2L || k >= v) {
    stop("`k` must be an integer satisfying 2 <= k < v.", call. = FALSE)
  }
  if (!is.numeric(r) || length(r) != 1L || r != floor(r) || r < 2L) {
    stop("`r` (number of replicates) must be an integer >= 2.", call. = FALSE)
  }
  k <- as.integer(k)
  r <- as.integer(r)

  if (v %% k != 0L) {
    stop(sprintf(
      "Equal-block alpha-lattice infeasibility: v = %d is not divisible by block size k = %d.",
      v, k
    ), call. = FALSE)
  }
  s <- as.integer(v %/% k)
  if (s < 2L) {
    stop("Alpha-lattice requires s = v / k >= 2 incomplete blocks per replicate.",
         call. = FALSE)
  }

  N_tot <- r * v
  if (is.null(field)) {
    field <- create_field_grid(nrows = r * s, ncols = k)
    rep_r <- s; rep_c <- k
    br <- 1L; bc <- k
  } else {
    if (!inherits(field, "agri_field") || !isTRUE(field$is_rectangular)) {
      stop("`field` must be a complete rectangular `agri_field`.", call. = FALSE)
    }
    if (field$n_plots != N_tot) {
      stop(sprintf("Field has %d plots, but alpha-lattice (v=%d, r=%d) requires %d plots.",
                   field$n_plots, v, r, N_tot), call. = FALSE)
    }
    # Resolve replicate geometry (rep_r * rep_c == v) and block geometry (br * bc == k) inside rep
    find_tiling <- function(R_out, C_out, area) {
      divs <- seq_len(area)[area %% seq_len(area) == 0L]
      valid <- divs[(R_out %% divs == 0L) & (C_out %% (area %/% divs) == 0L)]
      lapply(valid, function(h) c(h, area %/% h))
    }

    if (!is.null(rep_rows) && !is.null(rep_cols)) {
      rep_r <- as.integer(rep_rows); rep_c <- as.integer(rep_cols)
      if (rep_r * rep_c != v || field$nrows %% rep_r != 0L || field$ncols %% rep_c != 0L) {
        stop("(`rep_rows`, `rep_cols`) must multiply to v and tile `field`.", call. = FALSE)
      }
      rep_cands <- list(c(rep_r, rep_c))
    } else {
      rep_cands <- find_tiling(field$nrows, field$ncols, v)
      if (length(rep_cands) == 0L) {
        stop(sprintf("Cannot tile %dx%d field into contiguous replicates of size v=%d.",
                     field$nrows, field$ncols, v), call. = FALSE)
      }
    }

    chosen <- NULL
    for (rc in rep_cands) {
      if (!is.null(block_rows) && !is.null(block_cols)) {
        br_t <- as.integer(block_rows); bc_t <- as.integer(block_cols)
        if (br_t * bc_t == k && rc[1L] %% br_t == 0L && rc[2L] %% bc_t == 0L) {
          chosen <- c(rc[1L], rc[2L], br_t, bc_t)
          break
        }
      } else {
        blk_cands <- find_tiling(rc[1L], rc[2L], k)
        if (length(blk_cands) > 0L) {
          # Prefer most compact block/replicate pairing
          perims <- sapply(blk_cands, function(bc_pair) {
            bc_pair[1L] * field$row_spacing + bc_pair[2L] * field$col_spacing
          })
          best_b <- blk_cands[[which.min(perims)]]
          chosen <- c(rc[1L], rc[2L], best_b[1L], best_b[2L])
          break
        }
      }
    }
    if (is.null(chosen)) {
      stop(sprintf("Cannot nest contiguous blocks of size k=%d inside contiguous replicates of size v=%d on %dx%d grid.",
                   k, v, field$nrows, field$ncols), call. = FALSE)
    }
    rep_r <- chosen[1L]; rep_c <- chosen[2L]
    br <- chosen[3L]; bc <- chosen[4L]
  }

  # Build blocks from generating array A (k x r) over Z_s
  blocks_from_array <- function(A) {
    # Returns list of length r, each an integer matrix (s x k) of treatment indices 1..v
    reps_list <- vector("list", r)
    for (p in seq_len(r)) {
      mat <- matrix(0L, nrow = s, ncol = k)
      for (j in seq_len(k)) {
        for (u in seq_len(s)) {
          blk_idx <- ((u - 1L + A[j, p]) %% s) + 1L
          trt_id <- (j - 1L) * s + u
          mat[blk_idx, j] <- trt_id
        }
      }
      reps_list[[p]] <- mat
    }
    reps_list
  }

  eval_alpha_array <- function(A) {
    reps_list <- blocks_from_array(A)
    N_inc <- matrix(0L, nrow = v, ncol = r * s)
    col_ptr <- 0L
    for (p in seq_len(r)) {
      mat <- reps_list[[p]]
      for (blk in seq_len(s)) {
        col_ptr <- col_ptr + 1L
        N_inc[mat[blk, ], col_ptr] <- 1L
      }
    }
    conc <- tcrossprod(N_inc)
    lam_vals <- conc[upper.tri(conc)]
    span <- max(lam_vals) - min(lam_vals)
    # Information matrix C_trt = r I_v - (1/k) N_inc N_inc^T (eliminating blocks; reps are orthogonal!)
    C_trt <- r * diag(v) - conc / k
    C_trt <- 0.5 * (C_trt + t(C_trt))
    ev <- sort(eigen(C_trt, symmetric = TRUE, only.values = TRUE)$values)[-1L]
    if (any(ev <= 1e-8)) {
      return(list(connected = FALSE, score = 1e6 + sum((lam_vals - mean(lam_vals))^2)))
    }
    avg_var <- sum(1 / ev)
    list(connected = TRUE, span = span, score = span * 100 + avg_var,
         lam_vals = lam_vals, E_A = (v - 1) / (r * avg_var))
  }

  best_A <- with_reproducible_seed(seed, {
    # Candidate 1: Patterson & Williams cyclic array a[j,p] = (j-1)*(p-1) mod s
    A_pw <- outer(seq_len(k) - 1L, seq_len(r) - 1L, "*") %% s
    best_eval <- eval_alpha_array(A_pw)
    best_mat <- A_pw

    # Coordinate refinement / random restarts if not already connected alpha(0,1) or suboptimal
    n_tries <- if (isTRUE(best_eval$connected) && best_eval$span <= 1L) 20L else 250L
    for (tr_i in seq_len(n_tries)) {
      A_try <- if (tr_i == 1L) A_pw else matrix(sample.int(s, k * r, replace = TRUE) - 1L, nrow = k, ncol = r)
      A_try[1L, ] <- 0L
      A_try[, 1L] <- 0L
      cur_eval <- eval_alpha_array(A_try)
      # Coordinate descent over entries j>=2, p>=2
      improved <- TRUE
      while (improved) {
        improved <- FALSE
        for (j in seq(2L, k)) {
          for (p in seq(2L, r)) {
            orig <- A_try[j, p]
            for (cand_val in seq_len(s) - 1L) {
              if (cand_val == orig) next
              A_try[j, p] <- cand_val
              ev_c <- eval_alpha_array(A_try)
              if (ev_c$score < cur_eval$score - 1e-10) {
                cur_eval <- ev_c
                orig <- cand_val
                improved <- TRUE
              }
            }
            A_try[j, p] <- orig
          }
        }
      }
      if (cur_eval$score < best_eval$score - 1e-10) {
        best_eval <- cur_eval
        best_mat <- A_try
      }
      if (isTRUE(best_eval$connected) && best_eval$span <= 1L && tr_i >= 15L) break
    }
    best_mat
  })

  alpha_eval <- eval_alpha_array(best_A)
  if (!isTRUE(alpha_eval$connected)) {
    stop("Failed to construct a connected alpha-lattice design for these parameters.",
         call. = FALSE)
  }
  reps_list <- blocks_from_array(best_A)

  # Map replicates and incomplete blocks onto contiguous tiles of `field`
  layout <- field$plots
  n_rep_cols <- field$ncols %/% rep_c
  rep_r_idx <- ((layout$row - 1L) %/% rep_r) + 1L
  rep_c_idx <- ((layout$col - 1L) %/% rep_c) + 1L
  rep_id <- (rep_r_idx - 1L) * n_rep_cols + rep_c_idx

  row_in_rep <- ((layout$row - 1L) %% rep_r) + 1L
  col_in_rep <- ((layout$col - 1L) %% rep_c) + 1L
  n_blk_cols <- rep_c %/% bc
  blk_r_in_rep <- ((row_in_rep - 1L) %/% br) + 1L
  blk_c_in_rep <- ((col_in_rep - 1L) %/% bc) + 1L
  blk_in_rep <- (blk_r_in_rep - 1L) * n_blk_cols + blk_c_in_rep
  global_blk_id <- (rep_id - 1L) * s + blk_in_rep

  trt_idx <- with_reproducible_seed(seed, {
    rep_perm <- sample.int(r)
    sym_perm <- sample.int(v)
    out <- integer(N_tot)
    for (rp in seq_len(r)) {
      mat <- reps_list[[rep_perm[rp]]]
      blk_perm <- sample.int(s)
      for (bk in seq_len(s)) {
        trts_bk <- sym_perm[mat[blk_perm[bk], ]]
        pos <- which(rep_id == rp & blk_in_rep == bk)
        out[pos] <- trts_bk[sample.int(k)]
      }
    }
    out
  })

  layout$rep <- factor(paste0("Rep", rep_id), levels = paste0("Rep", seq_len(r)))
  layout$block_in_rep <- factor(paste0("B", blk_in_rep), levels = paste0("B", seq_len(s)))
  layout$block <- factor(paste0("R", rep_id, "_B", blk_in_rep),
                         levels = paste0("R", rep(seq_len(r), each = s),
                                         "_B", rep(seq_len(s), times = r)))
  layout$trt_idx <- trt_idx
  layout$treatment <- factor(treatments$labels[trt_idx], levels = treatments$labels)

  # Verify resolvability explicitly
  for (rp in levels(layout$rep)) {
    sub <- layout$trt_idx[layout$rep == rp]
    if (!identical(sort(sub), seq_len(v))) {
      stop("Internal error: alpha-lattice resolvability check failed.", call. = FALSE)
    }
  }

  X_trt <- stats::model.matrix(~ factor(trt_idx, levels = seq_len(v)) - 1)
  X_nuis <- stats::model.matrix(~ layout$rep + layout$block)
  C_trt <- compute_reduced_info_matrix(X_trt, X_nuis)
  reps_vec <- rep(r, v)
  eff <- design_efficiency(C_trt, reps = reps_vec)

  conc_vals <- sort(unique(alpha_eval$lam_vals))
  alpha_class <- paste0("alpha(", paste(conc_vals, collapse = ","), ")")

  new_agri_design(
    design_type = "alpha_lattice",
    field = field,
    treatments = treatments,
    layout = layout,
    replication = reps_vec,
    efficiency = eff,
    metadata = list(
      seed = seed,
      v = v, k = k, s = s, r = r,
      alpha_class = alpha_class,
      concurrence_range = range(alpha_eval$lam_vals),
      generating_array = best_A,
      rep_rows = rep_r, rep_cols = rep_c,
      block_rows = br, block_cols = bc,
      residual_df_intrablock = N_tot - r * s - v + 1L
    )
  )
}
