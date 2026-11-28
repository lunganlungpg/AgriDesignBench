#' Create a Rectangular or Masked Agricultural Field Grid
#'
#' @description
#' Constructs an \code{agri_field} object representing an agricultural field
#' trial layout of \code{nrows} by \code{ncols} experimental plots, with
#' configurable physical plot dimensions, optional irregular boundary masks,
#' and row-major, column-major, or serpentine plot numbering.
#'
#' @details
#' For an active plot \eqn{p \in \{1, \dots, N\}} at grid index
#' \eqn{(r_p, c_p)}, physical centroid coordinates are defined as
#' \deqn{x_p = (r_p - 0.5)\,\Delta_r, \qquad y_p = (c_p - 0.5)\,\Delta_c,}
#' where \eqn{\Delta_r} is \code{row_spacing} and \eqn{\Delta_c} is
#' \code{col_spacing}. Normalized coordinates \code{x_norm} and \code{y_norm}
#' map row and column indices linearly onto \eqn{[-1, 1]} (or \eqn{0} when the
#' corresponding dimension has length 1) for scale-invariant fertility trend
#' specification.
#'
#' @param nrows Positive integer number of field rows.
#' @param ncols Positive integer number of field columns.
#' @param row_spacing Positive numeric length of one plot along the row axis.
#' @param col_spacing Positive numeric width of one plot along the column axis.
#' @param active_mask Optional logical matrix of dimension
#'   \code{c(nrows, ncols)} indicating active plots (\code{TRUE}) versus
#'   unusable/excluded plots (\code{FALSE}). Defaults to a complete rectangle.
#' @param plot_id_order Ordering convention for assigning \code{plot_id}:
#'   \code{"row_major"} (default), \code{"serpentine"} (alternating column
#'   direction across consecutive rows), or \code{"col_major"}.
#'
#' @return An S3 object of class \code{"agri_field"} containing:
#' \describe{
#'   \item{plots}{Data frame with columns \code{plot_id}, \code{row},
#'     \code{col}, \code{x}, \code{y}, \code{x_norm}, \code{y_norm}.}
#'   \item{nrows, ncols}{Grid dimensions.}
#'   \item{n_plots}{Number of active plots \eqn{N}.}
#'   \item{row_spacing, col_spacing}{Physical plot dimensions.}
#'   \item{active_mask}{Logical \code{nrows x ncols} matrix.}
#'   \item{is_rectangular}{Logical scalar indicating whether all
#'     \code{nrows * ncols} plots are active.}
#'   \item{plot_id_order}{Plot ordering convention.}
#' }
#'
#' @references
#' Cochran, W. G., & Cox, G. M. (1957). \emph{Experimental Designs} (2nd ed.).
#' John Wiley & Sons.
#'
#' @examples
#' fld <- create_field_grid(nrows = 6, ncols = 6, row_spacing = 2, col_spacing = 1)
#' print(fld)
#' @export
create_field_grid <- function(nrows,
                              ncols,
                              row_spacing = 1,
                              col_spacing = 1,
                              active_mask = NULL,
                              plot_id_order = c("row_major", "serpentine", "col_major")) {
  plot_id_order <- match.arg(plot_id_order)
  if (!is.numeric(nrows) || length(nrows) != 1L || is.na(nrows) ||
      nrows < 1 || nrows != floor(nrows)) {
    stop("`nrows` must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(ncols) || length(ncols) != 1L || is.na(ncols) ||
      ncols < 1 || ncols != floor(ncols)) {
    stop("`ncols` must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(row_spacing) || length(row_spacing) != 1L ||
      is.na(row_spacing) || row_spacing <= 0) {
    stop("`row_spacing` must be a positive finite numeric scalar.", call. = FALSE)
  }
  if (!is.numeric(col_spacing) || length(col_spacing) != 1L ||
      is.na(col_spacing) || col_spacing <= 0) {
    stop("`col_spacing` must be a positive finite numeric scalar.", call. = FALSE)
  }

  nrows <- as.integer(nrows)
  ncols <- as.integer(ncols)

  if (is.null(active_mask)) {
    active_mask <- matrix(TRUE, nrow = nrows, ncol = ncols)
  } else {
    if (!is.matrix(active_mask) || !is.logical(active_mask) ||
        !identical(dim(active_mask), c(nrows, ncols)) || anyNA(active_mask)) {
      stop("`active_mask` must be a logical matrix of dimension c(nrows, ncols) with no NAs.",
           call. = FALSE)
    }
  }

  n_plots <- sum(active_mask)
  if (n_plots < 2L) {
    stop("Field grid must contain at least 2 active plots.", call. = FALSE)
  }

  # Canonical (row, col) grid ordering
  grid_rc <- expand.grid(row = seq_len(nrows), col = seq_len(ncols))
  if (plot_id_order == "row_major") {
    ord <- order(grid_rc$row, grid_rc$col)
  } else if (plot_id_order == "col_major") {
    ord <- order(grid_rc$col, grid_rc$row)
  } else {
    # Serpentine: odd rows left-to-right, even rows right-to-left
    serp_col <- ifelse(grid_rc$row %% 2L == 1L, grid_rc$col, ncols - grid_rc$col + 1L)
    ord <- order(grid_rc$row, serp_col)
  }
  grid_rc <- grid_rc[ord, , drop = FALSE]

  keep <- active_mask[cbind(grid_rc$row, grid_rc$col)]
  plots <- grid_rc[keep, , drop = FALSE]
  rownames(plots) <- NULL

  plots$plot_id <- seq_len(nrow(plots))
  plots$x <- (plots$row - 0.5) * row_spacing
  plots$y <- (plots$col - 0.5) * col_spacing
  plots$x_norm <- if (nrows == 1L) rep(0, nrow(plots)) else (2 * (plots$row - 1) / (nrows - 1)) - 1
  plots$y_norm <- if (ncols == 1L) rep(0, nrow(plots)) else (2 * (plots$col - 1) / (ncols - 1)) - 1

  plots <- plots[, c("plot_id", "row", "col", "x", "y", "x_norm", "y_norm")]

  structure(
    list(
      plots = plots,
      nrows = nrows,
      ncols = ncols,
      n_plots = as.integer(n_plots),
      row_spacing = as.numeric(row_spacing),
      col_spacing = as.numeric(col_spacing),
      active_mask = active_mask,
      is_rectangular = (n_plots == nrows * ncols),
      plot_id_order = plot_id_order
    ),
    class = "agri_field"
  )
}

#' @rdname create_field_grid
#' @param x An \code{agri_field} object.
#' @param ... Additional arguments (unused).
#' @export
print.agri_field <- function(x, ...) {
  cat(sprintf("<agri_field> %d x %d grid (%d active plots; %.2f x %.2f spacing; %s)\n",
              x$nrows, x$ncols, x$n_plots, x$row_spacing, x$col_spacing,
              if (x$is_rectangular) "rectangular" else "masked"))
  invisible(x)
}

#' Compute Spatial Plot Adjacency Matrix
#'
#' @description
#' Builds the \eqn{N \times N} spatial neighborhood matrix for an
#' \code{agri_field} object using Rook (\eqn{|r_a-r_b| + |c_a-c_b| = 1}) or
#' Queen (\eqn{\max(|r_a-r_b|, |c_a-c_b|) = 1}) contiguity.
#'
#' @param field An \code{agri_field} object.
#' @param type Adjacency definition: \code{"rook"} (default) or \code{"queen"}.
#' @param row_normalized Logical; if \code{TRUE}, divides each row with positive
#'   degree by its number of neighbors (row-stochastic weights).
#' @param sparse Logical; if \code{TRUE} (default), returns a sparse
#'   \code{dgCMatrix} via \code{Matrix::Matrix}; otherwise returns a base numeric
#'   matrix.
#'
#' @return An \eqn{N \times N} symmetric adjacency matrix (or row-normalized
#'   weight matrix when \code{row_normalized = TRUE}).
#'
#' @examples
#' fld <- create_field_grid(4, 4)
#' W <- compute_adjacency(fld, type = "rook", sparse = FALSE)
#' sum(W) / 2
#' @export
compute_adjacency <- function(field,
                              type = c("rook", "queen"),
                              row_normalized = FALSE,
                              sparse = TRUE) {
  if (!inherits(field, "agri_field")) {
    stop("`field` must be an `agri_field` object.", call. = FALSE)
  }
  type <- match.arg(type)
  r <- field$plots$row
  c_idx <- field$plots$col

  dr <- abs(outer(r, r, "-"))
  dc <- abs(outer(c_idx, c_idx, "-"))

  adj <- if (type == "rook") {
    (dr + dc) == 1L
  } else {
    (pmax(dr, dc) == 1L)
  }
  storage.mode(adj) <- "double"
  diag(adj) <- 0

  if (isTRUE(row_normalized)) {
    rs <- rowSums(adj)
    nz <- rs > 0
    adj[nz, ] <- adj[nz, , drop = FALSE] / rs[nz]
  }

  if (isTRUE(sparse)) {
    return(Matrix::Matrix(adj, sparse = TRUE))
  }
  adj
}

#' Evaluate Spatial Field Fertility Trends
#'
#' @description
#' Computes deterministic or parameterized spatial fertility surfaces
#' \eqn{f(x_p, y_p)} across active plots of an \code{agri_field} object.
#'
#' @details
#' Supported trend surfaces (using normalized coordinates
#' \eqn{\tilde{x}_p, \tilde{y}_p \in [-1, 1]} and physical coordinates
#' \eqn{x_p, y_p}):
#' \itemize{
#'   \item \code{"homogeneous"}: \eqn{f = 0}.
#'   \item \code{"linear"}: \eqn{\beta_r \tilde{x}_p + \beta_c \tilde{y}_p}
#'     (default \code{beta_row = 1, beta_col = 0}).
#'   \item \code{"quadratic"}: \eqn{\beta_r \tilde{x}_p + \beta_c \tilde{y}_p +
#'     \gamma_{rr}\tilde{x}_p^2 + \gamma_{cc}\tilde{y}_p^2 + \gamma_{rc}\tilde{x}_p\tilde{y}_p}.
#'   \item \code{"sinusoidal"}: \eqn{A \sin(\omega_r \pi \tilde{x}_p + \omega_c \pi \tilde{y}_p + \phi_0)}.
#'   \item \code{"hotspot"}: mixture of Gaussian fertility patches
#'     \eqn{\sum_h w_h \exp(-\{(x_p - x_{0h})^2 + (y_p - y_{0h})^2\} / (2 s_h^2))}.
#'   \item \code{"step"}: abrupt zone discontinuity
#'     \eqn{\delta \cdot \mathbf{1}(\tilde{x}_p > c_0)} (or along column axis).
#' }
#' When \code{center = TRUE} (default), the vector is mean-centered across active
#' plots so \eqn{\sum_{p=1}^N f_p = 0}, maintaining strict identifiability of the
#' overall mean \eqn{\mu}.
#'
#' @param field An \code{agri_field} object.
#' @param trend_type Character string naming the fertility surface family.
#' @param params Named list of parameters for the chosen \code{trend_type}.
#' @param center Logical; if \code{TRUE} (default), centers the resulting trend
#'   vector to zero mean over active plots.
#'
#' @return Numeric vector of length \code{field$n_plots}.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' tr <- evaluate_field_trend(fld, "linear", list(beta_row = 2.0, beta_col = 0.5))
#' mean(tr)
#' @export
evaluate_field_trend <- function(field,
                                 trend_type = c("homogeneous", "linear", "quadratic",
                                                "sinusoidal", "hotspot", "step"),
                                 params = list(),
                                 center = TRUE) {
  if (!inherits(field, "agri_field")) {
    stop("`field` must be an `agri_field` object.", call. = FALSE)
  }
  trend_type <- match.arg(trend_type)
  xn <- field$plots$x_norm
  yn <- field$plots$y_norm
  xp <- field$plots$x
  yp <- field$plots$y
  n <- field$n_plots

  get_par <- function(name, default) {
    if (!is.null(params[[name]])) params[[name]] else default
  }

  f_val <- switch(
    trend_type,
    homogeneous = rep(0, n),
    linear = {
      beta_row <- get_par("beta_row", 1.0)
      beta_col <- get_par("beta_col", 0.0)
      beta_row * xn + beta_col * yn
    },
    quadratic = {
      beta_row <- get_par("beta_row", 1.0)
      beta_col <- get_par("beta_col", 0.0)
      gamma_rr <- get_par("gamma_rr", 0.5)
      gamma_cc <- get_par("gamma_cc", 0.5)
      gamma_rc <- get_par("gamma_rc", 0.0)
      beta_row * xn + beta_col * yn + gamma_rr * (xn^2) + gamma_cc * (yn^2) + gamma_rc * xn * yn
    },
    sinusoidal = {
      amp <- get_par("amplitude", 1.0)
      freq_r <- get_par("freq_row", 2.0)
      freq_c <- get_par("freq_col", 0.0)
      phase <- get_par("phase", 0.0)
      amp * sin(freq_r * pi * xn + freq_c * pi * yn + phase)
    },
    hotspot = {
      default_centers <- matrix(c(mean(range(xp)) * 0.7, mean(range(yp)) * 1.3), ncol = 2L)
      centers <- get_par("centers", default_centers)
      if (is.vector(centers)) centers <- matrix(centers, nrow = 1L)
      if (!is.matrix(centers) || ncol(centers) != 2L) {
        stop("`params$centers` for hotspot trend must be an H x 2 matrix of (x, y) coordinates.",
             call. = FALSE)
      }
      h_n <- nrow(centers)
      weights <- rep(get_par("weights", 2.0), length.out = h_n)
      default_scale <- 0.25 * max(diff(range(xp)), diff(range(yp)), 1)
      scales <- rep(get_par("scales", default_scale), length.out = h_n)
      if (any(scales <= 0)) stop("`params$scales` must be strictly positive.", call. = FALSE)
      acc <- rep(0, n)
      for (h in seq_len(h_n)) {
        d2 <- (xp - centers[h, 1L])^2 + (yp - centers[h, 2L])^2
        acc <- acc + weights[h] * exp(-d2 / (2 * scales[h]^2))
      }
      acc
    },
    step = {
      delta <- get_par("delta", 2.0)
      axis <- get_par("axis", "row")
      cutoff <- get_par("cutoff", 0.0)
      coord <- if (axis == "row") {
        xn
      } else if (axis == "col") {
        yn
      } else {
        stop("`params$axis` for step trend must be 'row' or 'col'.", call. = FALSE)
      }
      delta * as.numeric(coord > cutoff)
    }
  )

  if (isTRUE(center)) {
    f_val <- f_val - mean(f_val)
  }
  as.numeric(f_val)
}

#' Simulate Missing Experimental Units and Crop Failures
#'
#' @description
#' Generates missing-plot masks under Missing Completely at Random (MCAR),
#' spatially clustered Missing at Random (MAR_spatial), or yield-dependent
#' Missing Not at Random (MNAR_threshold) mechanisms.
#'
#' @param field An \code{agri_field} object.
#' @param prop_miss Target missingness proportion in \eqn{[0, 0.5]}.
#' @param mechanism Missingness mechanism: \code{"MCAR"}, \code{"MAR_spatial"},
#'   or \code{"MNAR_threshold"}.
#' @param y_latent Optional numeric vector of length \code{field$n_plots}
#'   required when \code{mechanism = "MNAR_threshold"}.
#' @param params Optional list of mechanism-specific parameters:
#'   \itemize{
#'     \item \code{exact_count}: logical (default \code{TRUE}) for MCAR fixed count vs Bernoulli.
#'     \item \code{epicenter}: length-2 \code{(x, y)} for \code{"MAR_spatial"}.
#'     \item \code{radius_scale}: spatial decay scale for \code{"MAR_spatial"}.
#'     \item \code{direction}: \code{"low"} (default, crop failure) or \code{"high"} for MNAR.
#'   }
#' @param seed Optional integer seed (restores global RNG state on exit).
#'
#' @return A list with logical vector \code{is_missing}, integer \code{n_missing},
#'   realized proportion \code{prop_realized}, and \code{mechanism}.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' miss <- simulate_missing_plots(fld, prop_miss = 0.1, mechanism = "MCAR", seed = 42)
#' miss$n_missing
#' @export
simulate_missing_plots <- function(field,
                                   prop_miss = 0,
                                   mechanism = c("MCAR", "MAR_spatial", "MNAR_threshold"),
                                   y_latent = NULL,
                                   params = list(),
                                   seed = NULL) {
  if (!inherits(field, "agri_field")) {
    stop("`field` must be an `agri_field` object.", call. = FALSE)
  }
  mechanism <- match.arg(mechanism)
  if (!is.numeric(prop_miss) || length(prop_miss) != 1L ||
      is.na(prop_miss) || prop_miss < 0 || prop_miss > 0.5) {
    stop("`prop_miss` must lie in [0, 0.5].", call. = FALSE)
  }
  n <- field$n_plots
  if (prop_miss == 0) {
    return(list(
      is_missing = rep(FALSE, n),
      n_missing = 0L,
      prop_realized = 0,
      mechanism = mechanism
    ))
  }

  target_n <- as.integer(round(n * prop_miss))
  if (target_n == 0L) {
    return(list(
      is_missing = rep(FALSE, n),
      n_missing = 0L,
      prop_realized = 0,
      mechanism = mechanism
    ))
  }

  run_miss <- function() {
    if (mechanism == "MCAR") {
      exact_count <- if (!is.null(params$exact_count)) isTRUE(params$exact_count) else TRUE
      if (exact_count) {
        idx <- sample.int(n, size = target_n, replace = FALSE)
        mask <- rep(FALSE, n)
        mask[idx] <- TRUE
      } else {
        mask <- stats::rbinom(n, size = 1L, prob = prop_miss) == 1L
      }
      return(mask)
    }

    if (mechanism == "MAR_spatial") {
      xp <- field$plots$x
      yp <- field$plots$y
      epicenter <- if (!is.null(params$epicenter)) {
        params$epicenter
      } else {
        c(stats::runif(1L, min(xp), max(xp)), stats::runif(1L, min(yp), max(yp)))
      }
      scale_d <- if (!is.null(params$radius_scale)) {
        params$radius_scale
      } else {
        0.25 * max(diff(range(xp)), diff(range(yp)), 1)
      }
      dist2 <- (xp - epicenter[1L])^2 + (yp - epicenter[2L])^2
      weights <- exp(-dist2 / (2 * scale_d^2)) + 1e-6
      idx <- sample.int(n, size = target_n, replace = FALSE, prob = weights)
      mask <- rep(FALSE, n)
      mask[idx] <- TRUE
      return(mask)
    }

    # MNAR_threshold
    if (is.null(y_latent) || !is.numeric(y_latent) || length(y_latent) != n || anyNA(y_latent)) {
      stop("`y_latent` (numeric vector of length n_plots with no NAs) is required for MNAR_threshold.",
           call. = FALSE)
    }
    direction <- if (!is.null(params$direction)) params$direction else "low"
    if (direction == "low") {
      ord <- order(y_latent, decreasing = FALSE)
    } else if (direction == "high") {
      ord <- order(y_latent, decreasing = TRUE)
    } else {
      stop("`params$direction` must be 'low' or 'high'.", call. = FALSE)
    }
    mask <- rep(FALSE, n)
    mask[ord[seq_len(target_n)]] <- TRUE
    mask
  }

  is_miss <- with_reproducible_seed(seed, run_miss())
  list(
    is_missing = is_miss,
    n_missing = as.integer(sum(is_miss)),
    prop_realized = mean(is_miss),
    mechanism = mechanism
  )
}
