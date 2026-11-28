#' Generate a Randomized Complete Block Design (RCBD)
#'
#' @description
#' Partitions a rectangular \code{agri_field} into \eqn{b} contiguous
#' rectangular blocks of size \eqn{k = t} (\eqn{b_r \times b_c = t}) and
#' independently randomizes all \eqn{t} treatments within each block.
#'
#' @details
#' Unlike abstract label-only RCBD generators, \code{design_rcbd} enforces
#' contiguous spatial block geometry: \code{block_rows * block_cols == t},
#' \code{block_rows | field$nrows}, and \code{block_cols | field$ncols}, so blocks
#' never silently wrap across row breaks. When \code{block_rows} and
#' \code{block_cols} are omitted, \code{orientation} selects a valid tiling:
#' \itemize{
#'   \item \code{"row"}: \eqn{1 \times t} horizontal blocks along rows.
#'   \item \code{"col"}: \eqn{t \times 1} vertical blocks down columns.
#'   \item \code{"compact"}: factor pair \eqn{(b_r, b_c)} with \eqn{b_r b_c = t}
#'     minimizing perimeter \eqn{b_r + b_c} that cleanly tiles the field grid.
#' }
#'
#' @param field An \code{agri_field} object (must be complete rectangular).
#' @param treatments An \code{agri_treatments} object (or integer \eqn{t \ge 2}).
#' @param block_rows Optional integer height of each block in field rows.
#' @param block_cols Optional integer width of each block in field columns.
#' @param orientation Block geometry selector when \code{block_rows}/\code{block_cols}
#'   are \code{NULL}: \code{"row"} (default), \code{"col"}, or \code{"compact"}.
#' @param seed Optional integer seed or L'Ecuyer-CMRG RNG vector.
#'
#' @return An S3 object of class \code{"agri_design"} with \code{design_type = "rcbd"}.
#'
#' @references
#' Cochran, W. G., & Cox, G. M. (1957). \emph{Experimental Designs} (2nd ed.).
#' John Wiley & Sons.
#'
#' @examples
#' fld <- create_field_grid(12, 12)
#' trt <- define_treatments(6)
#' d_rcbd <- design_rcbd(fld, trt, orientation = "compact", seed = 42)
#' print(d_rcbd)
#' @export
design_rcbd <- function(field,
                        treatments,
                        block_rows = NULL,
                        block_cols = NULL,
                        orientation = c("row", "col", "compact"),
                        seed = NULL) {
  if (!inherits(field, "agri_field")) {
    stop("`field` must be an `agri_field` object.", call. = FALSE)
  }
  if (!isTRUE(field$is_rectangular)) {
    stop("Contiguous spatial RCBD requires a complete rectangular `agri_field`.", call. = FALSE)
  }
  if (!inherits(treatments, "agri_treatments")) {
    treatments <- define_treatments(n_treatments = treatments)
  }
  orientation <- match.arg(orientation)
  t_n <- treatments$n_treatments
  R <- field$nrows
  C <- field$ncols

  if (!is.null(block_rows) || !is.null(block_cols)) {
    if (is.null(block_rows) || is.null(block_cols)) {
      stop("Specify both `block_rows` and `block_cols`, or leave both NULL to use `orientation`.",
           call. = FALSE)
    }
    br <- as.integer(block_rows)
    bc <- as.integer(block_cols)
    if (br < 1L || bc < 1L || br * bc != t_n) {
      stop(sprintf("Block geometry (%d x %d) must have area equal to t = %d treatments.",
                   br, bc, t_n), call. = FALSE)
    }
    if (R %% br != 0L || C %% bc != 0L) {
      stop(sprintf("Block geometry (%d x %d) does not tile the %d x %d field without wrap-around.",
                   br, bc, R, C), call. = FALSE)
    }
  } else {
    if (orientation == "row") {
      br <- 1L
      bc <- t_n
      if (C %% bc != 0L) {
        stop(sprintf("Row-oriented 1 x %d RCBD blocks cannot tile %d columns cleanly.", t_n, C),
             call. = FALSE)
      }
    } else if (orientation == "col") {
      br <- t_n
      bc <- 1L
      if (R %% br != 0L) {
        stop(sprintf("Column-oriented %d x 1 RCBD blocks cannot tile %d rows cleanly.", t_n, R),
             call. = FALSE)
      }
    } else {
      # Find all valid factor pairs (br, bc) tiling R x C with br*bc == t_n
      divs <- seq_len(t_n)[t_n %% seq_len(t_n) == 0L]
      valid <- divs[(R %% divs == 0L) & (C %% (t_n %/% divs) == 0L)]
      if (length(valid) == 0L) {
        stop(sprintf("No contiguous rectangular block of size %d can tile a %d x %d grid.",
                     t_n, R, C), call. = FALSE)
      }
      # Minimize spatial perimeter (br * row_spacing + bc * col_spacing)
      perims <- valid * field$row_spacing + (t_n %/% valid) * field$col_spacing
      br <- valid[which.min(perims)]
      bc <- as.integer(t_n %/% br)
    }
  }

  n_br <- as.integer(R %/% br)
  n_bc <- as.integer(C %/% bc)
  n_blocks <- n_br * n_bc
  if (n_blocks < 2L) {
    stop("RCBD requires at least 2 blocks (replications).", call. = FALSE)
  }

  layout <- field$plots
  blk_r_idx <- ((layout$row - 1L) %/% br) + 1L
  blk_c_idx <- ((layout$col - 1L) %/% bc) + 1L
  block_id <- (blk_r_idx - 1L) * n_bc + blk_c_idx

  trt_idx <- with_reproducible_seed(seed, {
    out <- integer(nrow(layout))
    for (b in seq_len(n_blocks)) {
      pos <- which(block_id == b)
      out[pos] <- sample.int(t_n)
    }
    out
  })

  layout$block <- factor(paste0("B", block_id), levels = paste0("B", seq_len(n_blocks)))
  layout$block_idx <- as.integer(block_id)
  layout$trt_idx <- trt_idx
  layout$treatment <- factor(treatments$labels[trt_idx], levels = treatments$labels)

  X_trt <- stats::model.matrix(~ factor(trt_idx, levels = seq_len(t_n)) - 1)
  X_nuis <- stats::model.matrix(~ layout$block)
  C_trt <- compute_reduced_info_matrix(X_trt, X_nuis)
  reps_vec <- rep(n_blocks, t_n)
  eff <- design_efficiency(C_trt, reps = reps_vec)

  new_agri_design(
    design_type = "rcbd",
    field = field,
    treatments = treatments,
    layout = layout,
    replication = reps_vec,
    efficiency = eff,
    metadata = list(
      seed = seed,
      n_blocks = n_blocks,
      block_rows = br,
      block_cols = bc,
      residual_df_complete = (n_blocks - 1L) * (t_n - 1L)
    )
  )
}
