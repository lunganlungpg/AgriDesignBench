# Internal colorblind-safe Okabe-Ito extended palette
.adb_palette <- function(n) {
  base_cols <- c(
    "#0072B2", "#E69F00", "#009E73", "#D55E00",
    "#CC79A7", "#56B4E9", "#F0E442", "#332288", "#882255"
  )
  if (n <= length(base_cols)) {
    return(base_cols[seq_len(n)])
  }
  grDevices::hcl.colors(n, palette = "Dark 3")
}

# Internal vector shape glyph drawer on active base plot device
.draw_shape_glyph <- function(cx, cy, r, shape_id, fill_col, border_col = "#111827") {
  sid <- ((shape_id - 1L) %% 6L) + 1L
  if (sid == 1L) {
    ang <- seq(0, 2 * pi, length.out = 37L)
    graphics::polygon(cx + r * cos(ang), cy + r * sin(ang),
                      col = fill_col, border = border_col, lwd = 1.1)
  } else if (sid == 2L) {
    s <- r * 0.88
    graphics::rect(cx - s, cy - s, cx + s, cy + s,
                   col = fill_col, border = border_col, lwd = 1.1)
  } else if (sid == 3L) {
    d <- r * 1.05
    graphics::polygon(c(cx, cx + d, cx, cx - d), c(cy - d, cy, cy + d, cy),
                      col = fill_col, border = border_col, lwd = 1.1)
  } else if (sid == 4L) {
    # Upward triangle (visually up on top-down ylim axis -> smaller y is up)
    graphics::polygon(c(cx, cx + r, cx - r), c(cy - r, cy + r * 0.85, cy + r * 0.85),
                      col = fill_col, border = border_col, lwd = 1.1)
  } else if (sid == 5L) {
    # Downward triangle
    graphics::polygon(c(cx - r, cx + r, cx), c(cy - r * 0.85, cy - r * 0.85, cy + r),
                      col = fill_col, border = border_col, lwd = 1.1)
  } else {
    ang <- seq(0, 2 * pi, length.out = 7L)[-7L] + pi / 6
    graphics::polygon(cx + r * cos(ang), cy + r * sin(ang),
                      col = fill_col, border = border_col, lwd = 1.1)
  }
  if (shape_id > 6L) {
    ang2 <- seq(0, 2 * pi, length.out = 21L)
    graphics::polygon(cx + 0.35 * r * cos(ang2), cy + 0.35 * r * sin(ang2),
                      col = "#FFFFFF", border = border_col, lwd = 0.8)
  }
}

# Internal helper: draw stratum edges across mismatching neighboring cells
.draw_stratum_borders <- function(df, group_col, nrows, ncols, col = "#111827",
                                  lwd = 2.4, lty = 1L) {
  if (!(group_col %in% names(df))) {
    return(invisible(NULL))
  }
  gmat <- matrix(NA_integer_, nrow = nrows, ncol = ncols)
  gvals <- as.integer(factor(df[[group_col]]))
  gmat[cbind(df$row, df$col)] <- gvals

  for (r in seq_len(nrows)) {
    for (c in seq_len(ncols)) {
      cur <- gmat[r, c]
      if (is.na(cur)) next
      # Top / bottom edges
      if (r == 1L || is.na(gmat[r - 1L, c]) || gmat[r - 1L, c] != cur) {
        graphics::segments(c - 0.5, r - 0.5, c + 0.5, r - 0.5, col = col, lwd = lwd, lty = lty)
      }
      if (r == nrows || is.na(gmat[r + 1L, c]) || gmat[r + 1L, c] != cur) {
        graphics::segments(c - 0.5, r + 0.5, c + 0.5, r + 0.5, col = col, lwd = lwd, lty = lty)
      }
      # Left / right edges
      if (c == 1L || is.na(gmat[r, c - 1L]) || gmat[r, c - 1L] != cur) {
        graphics::segments(c - 0.5, r - 0.5, c - 0.5, r + 0.5, col = col, lwd = lwd, lty = lty)
      }
      if (c == ncols || is.na(gmat[r, c + 1L]) || gmat[r, c + 1L] != cur) {
        graphics::segments(c + 0.5, r - 0.5, c + 0.5, r + 0.5, col = col, lwd = lwd, lty = lty)
      }
    }
  }
  invisible(NULL)
}

#' Plot Agricultural Field Trial Layout with Blocking Geometry and Plot Shapes
#'
#' @description
#' Renders a geometric field map for an \code{agri_design} or
#' \code{agri_trial_data} object, displaying each plot's treatment color, distinct
#' treatment shape glyph, contiguous blocking/replicate borders, and any
#' missing experimental units.
#'
#' @param x An \code{agri_design} or \code{agri_trial_data} object.
#' @param show_blocks Logical; draw stratum boundaries for blocks, replicates,
#'   or squares when present (default \code{TRUE}).
#' @param show_labels Logical; print concise treatment labels on plots (default
#'   \code{TRUE}).
#' @param show_shapes Logical; draw distinct geometric shapes per treatment for
#'   color-blind-friendly visual interpretation (default \code{TRUE}).
#' @param palette Optional character vector of hex colors of length \code{t}.
#' @param main Optional plot title.
#' @param ... Additional arguments reserved for S3 compatibility.
#'
#' @return Invisibly returns \code{x}.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6)
#' des <- design_latin_square(fld, trt, seed = 42)
#' plot_field_layout(des)
#' @export
plot_field_layout <- function(x,
                              show_blocks = TRUE,
                              show_labels = TRUE,
                              show_shapes = TRUE,
                              palette = NULL,
                              main = NULL,
                              ...) {
  if (inherits(x, "agri_trial_data")) {
    des <- x$design
    df <- x$data
  } else if (inherits(x, "agri_design")) {
    des <- x
    df <- x$layout
  } else {
    stop("`x` must be an `agri_design` or `agri_trial_data` object.", call. = FALSE)
  }

  nrows <- des$field$nrows
  ncols <- des$field$ncols
  t_n <- des$treatments$n_treatments
  cols <- if (is.null(palette)) .adb_palette(t_n) else palette
  if (length(cols) < t_n) {
    stop("`palette` must provide at least `n_treatments` colors.", call. = FALSE)
  }

  has_missing <- "is_missing" %in% names(df)
  miss_flag <- if (has_missing) as.logical(df$is_missing) else rep(FALSE, nrow(df))
  if (has_missing) miss_flag[is.na(miss_flag)] <- FALSE

  if (is.null(main)) {
    main <- sprintf(
      "%s (%dx%d grid, t=%d, A-eff=%.3f)",
      toupper(gsub("_", " ", des$design_type)),
      nrows, ncols, t_n, des$efficiency$A_efficiency
    )
  }

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mar = c(3.8, 3.8, 3.0, 7.2), xpd = NA)

  graphics::plot(
    NA,
    xlim = c(0.4, ncols + 0.6),
    ylim = c(nrows + 0.6, 0.4),
    xlab = "Column",
    ylab = "Row",
    axes = FALSE,
    main = main,
    asp = 1
  )
  graphics::axis(1L, at = seq_len(ncols), cex.axis = 0.8)
  graphics::axis(2L, at = seq_len(nrows), las = 1L, cex.axis = 0.8)

  # Subtle soil canvas background
  graphics::rect(0.5, 0.5, ncols + 0.5, nrows + 0.5, col = "#F3F4F6", border = "#9CA3AF")

  for (i in seq_len(nrow(df))) {
    r <- df$row[i]
    c <- df$col[i]
    k <- df$trt_idx[i]
    base_col <- cols[k]
    fill_tint <- if (miss_flag[i]) {
      "#E5E7EB"
    } else {
      grDevices::adjustcolor(base_col, alpha.f = 0.24)
    }
    graphics::rect(c - 0.47, r - 0.47, c + 0.47, r + 0.47,
                   col = fill_tint, border = "#D1D5DB", lwd = 0.8)

    if (isTRUE(show_shapes) && !miss_flag[i]) {
      rad <- min(0.32, 2.2 / max(nrows, ncols))
      rad <- max(rad, 0.16)
      .draw_shape_glyph(c, r, r = rad, shape_id = k,
                        fill_col = grDevices::adjustcolor(base_col, alpha.f = 0.88),
                        border_col = "#1F2937")
    }

    if (miss_flag[i]) {
      graphics::segments(c - 0.35, r - 0.35, c + 0.35, r + 0.35, col = "#DC2626", lwd = 1.6)
      graphics::segments(c - 0.35, r + 0.35, c + 0.35, r - 0.35, col = "#DC2626", lwd = 1.6)
    } else if (isTRUE(show_labels)) {
      lbl <- as.character(df$treatment[i])
      txt_col <- if (isTRUE(show_shapes)) "#FFFFFF" else "#111827"
      cex_lbl <- if (max(nrows, ncols) <= 8L) 0.72 else 0.55
      graphics::text(c, r, labels = lbl, col = txt_col, cex = cex_lbl, font = 2L)
    }
  }

  if (isTRUE(show_blocks)) {
    if ("rep" %in% names(df)) {
      .draw_stratum_borders(df, "block", nrows, ncols, col = "#4B5563", lwd = 1.4, lty = 2L)
      .draw_stratum_borders(df, "rep", nrows, ncols, col = "#111827", lwd = 2.6, lty = 1L)
    } else if ("block" %in% names(df)) {
      .draw_stratum_borders(df, "block", nrows, ncols, col = "#111827", lwd = 2.4, lty = 1L)
    } else if ("square" %in% names(df)) {
      .draw_stratum_borders(df, "square", nrows, ncols, col = "#111827", lwd = 2.6, lty = 1L)
    }
  }

  # Outer legend with geometric shapes
  leg_x <- ncols + 0.85
  leg_y_start <- 0.8
  step_y <- min(0.85, max(0.35, (nrows - 0.4) / max(t_n + 1L, 4L)))
  graphics::text(leg_x, 0.4, labels = "Treatments", adj = c(0, 0.5), font = 2L, cex = 0.82)
  for (k in seq_len(t_n)) {
    yk <- leg_y_start + (k - 1L) * step_y
    if (isTRUE(show_shapes)) {
      .draw_shape_glyph(leg_x + 0.25, yk, r = 0.17, shape_id = k, fill_col = cols[k])
    } else {
      graphics::rect(leg_x + 0.08, yk - 0.14, leg_x + 0.42, yk + 0.14, col = cols[k], border = "#1F2937")
    }
    graphics::text(leg_x + 0.58, yk, labels = des$treatments$labels[k], adj = c(0, 0.5), cex = 0.78)
  }
  if (any(miss_flag)) {
    ym <- leg_y_start + t_n * step_y
    graphics::segments(leg_x + 0.1, ym - 0.14, leg_x + 0.4, ym + 0.14, col = "#DC2626", lwd = 1.6)
    graphics::segments(leg_x + 0.1, ym + 0.14, leg_x + 0.4, ym - 0.14, col = "#DC2626", lwd = 1.6)
    graphics::text(leg_x + 0.58, ym, labels = "Missing", adj = c(0, 0.5), cex = 0.78, col = "#DC2626")
  }

  invisible(x)
}

#' Plot 2D Spatial Surface Heatmaps (Yield, Trend, Error, Residuals, Missingness)
#'
#' @description
#' Visualizes spatial layers on the agricultural field grid using continuous
#' color heatmaps, optional contour lines, and missing-plot markers.
#'
#' @param x An \code{agri_trial_data} object (or \code{agri_fit} when
#'   \code{layer = "residual"}).
#' @param layer Character string: \code{"y"} (observed response),
#'   \code{"trend"} (fertility trend \eqn{f(x,y)}), \code{"error"} (simulated
#'   error \eqn{\varepsilon}), \code{"residual"} (model raw residuals), or
#'   \code{"missing"} (missingness indicator).
#' @param model_fit Optional \code{agri_fit} object when plotting
#'   \code{layer = "residual"} from an \code{agri_trial_data} input.
#' @param show_contours Logical; overlay contour isolines for continuous layers
#'   (default \code{TRUE}).
#' @param show_labels Logical; print rounded numeric cell values (default
#'   \code{FALSE}).
#' @param main Optional plot title.
#' @param ... Additional arguments reserved for S3 compatibility.
#'
#' @return Invisibly returns \code{x}.
#'
#' @examples
#' fld <- create_field_grid(8, 8)
#' des <- design_rcbd(fld, 4, orientation = "compact", seed = 1)
#' td <- simulate_trial_data(des, trend_type = "hotspot",
#'                           error_type = "ar1xar1",
#'                           error_params = list(rho_row = 0.7, rho_col = 0.6),
#'                           seed = 2)
#' plot_field_surface(td, layer = "trend")
#' @export
plot_field_surface <- function(x,
                               layer = c("y", "trend", "error", "residual", "missing"),
                               model_fit = NULL,
                               show_contours = TRUE,
                               show_labels = FALSE,
                               main = NULL,
                               ...) {
  layer <- match.arg(layer)
  if (inherits(x, "agri_fit")) {
    layer <- "residual"
    model_fit <- x
    df <- x$df_obs
    df$residual <- x$residuals_raw
    nrows <- max(df$row)
    ncols <- max(df$col)
  } else if (inherits(x, "agri_trial_data")) {
    df <- x$data
    nrows <- x$design$field$nrows
    ncols <- x$design$field$ncols
    if (layer == "residual") {
      if (is.null(model_fit) || !inherits(model_fit, "agri_fit")) {
        stop("Provide `model_fit` (an `agri_fit` object) for `layer = 'residual'`.",
             call. = FALSE)
      }
      df$residual <- NA_real_
      obs_ids <- model_fit$df_obs$plot_id
      m_idx <- match(obs_ids, df$plot_id)
      df$residual[m_idx[!is.na(m_idx)]] <- model_fit$residuals_raw[!is.na(m_idx)]
    }
  } else {
    stop("`x` must be an `agri_trial_data` or `agri_fit` object.", call. = FALSE)
  }

  vals <- switch(
    layer,
    y = df$y,
    trend = df$trend,
    error = df$error,
    residual = df$residual,
    missing = as.numeric(df$is_missing)
  )

  mat <- matrix(NA_real_, nrow = nrows, ncol = ncols)
  mat[cbind(df$row, df$col)] <- vals

  if (is.null(main)) {
    lbl_map <- c(
      y = "Observed Response Y",
      trend = sprintf(
        "Spatial Fertility Trend (%s)",
        if (inherits(x, "agri_trial_data")) x$trend_type else ""
      ),
      error = "Simulated Spatial Error",
      residual = "Model Raw Residuals",
      missing = "Missing Plot Mask (1 = Missing)"
    )
    main <- lbl_map[[layer]]
  }

  pal_cols <- if (layer == "missing") {
    c("#D1FAE5", "#EF4444")
  } else if (layer %in% c("trend", "error", "residual")) {
    grDevices::hcl.colors(64L, palette = "Blue-Red 3")
  } else {
    grDevices::hcl.colors(64L, palette = "YlGnBu", rev = TRUE)
  }

  # Orient image matrix cleanly so Row 1 is at the top of the plot
  img_mat <- t(mat[seq(nrows, 1L, by = -1L), , drop = FALSE])
  finite_vals <- vals[is.finite(vals)]
  zlim <- if (length(finite_vals) > 0L) range(finite_vals) else c(0, 1)
  if (diff(zlim) == 0) zlim <- zlim + c(-0.5, 0.5)

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mar = c(3.8, 3.8, 3.0, 5.5))

  graphics::image(
    x = seq_len(ncols),
    y = seq_len(nrows),
    z = img_mat,
    zlim = zlim,
    col = pal_cols,
    axes = FALSE,
    xlab = "Column",
    ylab = "Row",
    main = main,
    asp = 1
  )
  graphics::axis(1L, at = seq_len(ncols), cex.axis = 0.8)
  graphics::axis(2L, at = seq_len(nrows), labels = seq(nrows, 1L, by = -1L),
                 las = 1L, cex.axis = 0.8)
  graphics::box(col = "#374151")

  if (isTRUE(show_contours) && layer != "missing" &&
      length(unique(finite_vals)) >= 4L && nrows >= 3L && ncols >= 3L) {
    graphics::contour(
      x = seq_len(ncols),
      y = seq_len(nrows),
      z = img_mat,
      add = TRUE,
      drawlabels = TRUE,
      labcex = 0.65,
      col = grDevices::adjustcolor("#111827", alpha.f = 0.55)
    )
  }

  if (isTRUE(show_labels)) {
    for (i in seq_len(nrow(df))) {
      v <- vals[i]
      if (is.finite(v)) {
        y_pos <- nrows - df$row[i] + 1L
        graphics::text(df$col[i], y_pos, labels = sprintf("%.2f", v),
                       cex = 0.58, col = "#111827")
      }
    }
  }

  if ("is_missing" %in% names(df)) {
    miss_i <- which(df$is_missing)
    for (i in miss_i) {
      cx <- df$col[i]
      cy <- nrows - df$row[i] + 1L
      graphics::rect(cx - 0.5, cy - 0.5, cx + 0.5, cy + 0.5,
                     col = "#F3F4F6", border = "#9CA3AF")
      graphics::segments(cx - 0.35, cy - 0.35, cx + 0.35, cy + 0.35,
                         col = "#DC2626", lwd = 1.6)
      graphics::segments(cx - 0.35, cy + 0.35, cx + 0.35, cy - 0.35,
                         col = "#DC2626", lwd = 1.6)
    }
  }

  # Colorbar scale on right margin
  graphics::par(xpd = NA)
  usr <- graphics::par("usr")
  bar_x1 <- usr[2L] + diff(usr[1:2]) * 0.04
  bar_x2 <- bar_x1 + diff(usr[1:2]) * 0.045
  y_seq <- seq(usr[3L], usr[4L], length.out = length(pal_cols) + 1L)
  for (j in seq_along(pal_cols)) {
    graphics::rect(bar_x1, y_seq[j], bar_x2, y_seq[j + 1L], col = pal_cols[j], border = NA)
  }
  graphics::rect(bar_x1, usr[3L], bar_x2, usr[4L], border = "#374151")
  ticks <- seq(zlim[1L], zlim[2L], length.out = 5L)
  y_ticks <- seq(usr[3L], usr[4L], length.out = 5L)
  graphics::text(bar_x2 + diff(usr[1:2]) * 0.02, y_ticks,
                 labels = sprintf("%.2f", ticks), adj = c(0, 0.5), cex = 0.72)

  invisible(x)
}

#' Plot Spatial Correlation Matrix Heatmap or Distance-Decay Curve
#'
#' @description
#' Visualizes either the \eqn{N \times N} spatial correlation matrix or the
#' empirical correlation-vs-distance decay profile from an \code{agri_cov}
#' object (or \code{agri_trial_data}).
#'
#' @param x An \code{agri_cov} or \code{agri_trial_data} object.
#' @param type Character string: \code{"correlation"} (matrix heatmap) or
#'   \code{"variogram"} (correlation vs Euclidean plot separation).
#' @param field Optional \code{agri_field} required when \code{x} is an
#'   \code{agri_cov} object and \code{type = "variogram"}.
#' @param main Optional plot title.
#' @param ... Additional arguments reserved for S3 compatibility.
#'
#' @return Invisibly returns \code{x}.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' cv <- build_covariance_matrix(fld, "ar1xar1", nugget = 0.2,
#'                               params = list(rho_row = 0.8, rho_col = 0.6))
#' plot_covariance_heatmap(cv, type = "correlation")
#' plot_covariance_heatmap(cv, type = "variogram", field = fld)
#' @export
plot_covariance_heatmap <- function(x,
                                    type = c("correlation", "variogram"),
                                    field = NULL,
                                    main = NULL,
                                    ...) {
  type <- match.arg(type)
  if (inherits(x, "agri_trial_data")) {
    cov_obj <- x$cov_spec
    if (is.null(field)) field <- x$design$field
  } else if (inherits(x, "agri_cov")) {
    cov_obj <- x
  } else {
    stop("`x` must be an `agri_cov` or `agri_trial_data` object.", call. = FALSE)
  }

  R_corr <- cov_obj$R_corr
  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)

  if (type == "correlation") {
    n <- nrow(R_corr)
    pal <- grDevices::hcl.colors(64L, "YlOrRd", rev = TRUE)
    img <- t(R_corr[seq(n, 1L, by = -1L), , drop = FALSE])
    if (is.null(main)) {
      main <- sprintf("Correlation Matrix (%s, nugget=%.2f)",
                      cov_obj$error_type, cov_obj$nugget)
    }
    graphics::par(mar = c(3.8, 3.8, 3.0, 4.5))
    graphics::image(seq_len(n), seq_len(n), img, zlim = c(-1, 1), col = pal,
                    xlab = "Plot Index j", ylab = "Plot Index i",
                    main = main, axes = FALSE, asp = 1)
    graphics::axis(1L, cex.axis = 0.8)
    graphics::axis(2L, las = 1L, cex.axis = 0.8)
    graphics::box(col = "#374151")
  } else {
    if (is.null(field) || !inherits(field, "agri_field")) {
      stop("Provide `field` (an `agri_field` object) for `type = 'variogram'`.",
           call. = FALSE)
    }
    xp <- field$plots$x
    yp <- field$plots$y
    dmat <- sqrt(outer(xp, xp, "-")^2 + outer(yp, yp, "-")^2)
    ut <- upper.tri(dmat)
    d_vals <- dmat[ut]
    c_vals <- R_corr[ut]
    if (is.null(main)) {
      main <- sprintf("Spatial Correlation Decay (%s)", cov_obj$error_type)
    }
    graphics::par(mar = c(4.2, 4.2, 3.0, 1.5))
    graphics::plot(
      d_vals, c_vals,
      pch = 16L, cex = 0.65,
      col = grDevices::adjustcolor("#0072B2", alpha.f = 0.45),
      xlab = "Euclidean Distance",
      ylab = "Correlation",
      ylim = c(min(-0.1, min(c_vals)), 1.02),
      main = main,
      las = 1L
    )
    graphics::abline(h = 0, lty = 2L, col = "#9CA3AF")
    ord <- order(d_vals)
    bins <- cut(d_vals[ord], breaks = min(14L, max(4L, floor(sqrt(length(d_vals))))))
    bx <- tapply(d_vals[ord], bins, mean)
    by <- tapply(c_vals[ord], bins, mean)
    ok <- !is.na(bx) & !is.na(by)
    graphics::lines(bx[ok], by[ok], col = "#D55E00", lwd = 2.4)
  }

  invisible(x)
}

#' Plot Monte Carlo Benchmark Performance Graphs with Uncertainty Intervals
#'
#' @description
#' Generates grouped bar graphs with \eqn{\pm 1.96 \times \text{MCSE}} error
#' bars and nominal calibration reference lines across scenarios and
#' design-by-analysis strategies.
#'
#' @param x An \code{agri_benchmark} object or \code{agri_bench_summary} data
#'   frame.
#' @param metric Metric column name to display: one of \code{"rmse"},
#'   \code{"global_power"}, \code{"global_type1_error"}, \code{"ci_coverage"},
#'   \code{"relative_efficiency_mse"}, or \code{"se_ratio"}.
#' @param scenarios Optional character vector filtering scenario names.
#' @param main Optional plot title.
#' @param ... Additional arguments reserved for S3 compatibility.
#'
#' @return Invisibly returns \code{x}.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6, effects = c(-0.6, -0.6, 0, 0, 0.6, 0.6))
#' sc <- define_field_scenario("Linear", fld, trt, trend_type = "linear",
#'                             trend_params = list(beta_row = 2.0))
#' sts <- list(
#'   define_benchmark_strategy("CRD::OLS", design_crd, model_type = "lm_crd"),
#'   define_benchmark_strategy("RCBD::OLS", design_rcbd, model_type = "lm_rcbd")
#' )
#' b <- run_benchmark(list(sc), sts, n_iter = 20, verbose = FALSE)
#' plot_benchmark_metrics(b, metric = "rmse")
#' @export
plot_benchmark_metrics <- function(x,
                                   metric = c("rmse", "global_power",
                                              "global_type1_error", "ci_coverage",
                                              "relative_efficiency_mse", "se_ratio"),
                                   scenarios = NULL,
                                   main = NULL,
                                   ...) {
  metric <- match.arg(metric)
  df <- if (inherits(x, "agri_benchmark")) x$summary else x
  if (!is.data.frame(df) || !("strategy" %in% names(df))) {
    stop("`x` must be an `agri_benchmark` or summary data frame.", call. = FALSE)
  }
  if (!is.null(scenarios)) {
    df <- df[df$scenario %in% scenarios, , drop = FALSE]
  }
  df <- df[!is.na(df[[metric]]), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop(sprintf("No non-NA observations available for metric '%s'.", metric), call. = FALSE)
  }

  mcse_map <- c(
    rmse = "rmse_mcse",
    global_power = "global_rejection_mcse",
    global_type1_error = "global_rejection_mcse",
    ci_coverage = "ci_coverage_mcse",
    relative_efficiency_mse = "relative_efficiency_mcse",
    se_ratio = NA_character_
  )
  mcse_col <- mcse_map[[metric]]
  ref_map <- c(
    rmse = NA_real_,
    global_power = 0.80,
    global_type1_error = 0.05,
    ci_coverage = 0.95,
    relative_efficiency_mse = 1.0,
    se_ratio = 1.0
  )
  ref_val <- ref_map[[metric]]

  sc_names <- unique(df$scenario)
  st_names <- unique(df$strategy)
  n_sc <- length(sc_names)
  n_st <- length(st_names)

  mat <- matrix(NA_real_, nrow = n_st, ncol = n_sc)
  err <- matrix(0, nrow = n_st, ncol = n_sc)
  for (i in seq_len(n_st)) {
    for (j in seq_len(n_sc)) {
      sub_ij <- df[df$strategy == st_names[i] & df$scenario == sc_names[j], , drop = FALSE]
      if (nrow(sub_ij) >= 1L) {
        mat[i, j] <- sub_ij[[metric]][1L]
        if (!is.na(mcse_col) && (mcse_col %in% names(sub_ij)) && !is.na(sub_ij[[mcse_col]][1L])) {
          err[i, j] <- 1.96 * sub_ij[[mcse_col]][1L]
        }
      }
    }
  }

  cols <- .adb_palette(n_st)
  ylim_hi <- max(mat + err, ref_val, na.rm = TRUE) * 1.15
  ylim_lo <- min(0, min(mat - err, na.rm = TRUE) * 1.05)

  if (is.null(main)) {
    main <- sprintf("Benchmark Comparison: %s (+/- 1.96 MCSE)", metric)
  }

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mar = c(5.2, 4.6, 3.0, 11.0), xpd = NA)

  bp <- graphics::barplot(
    mat, beside = TRUE, col = cols, border = NA,
    names.arg = sc_names, las = 1L,
    ylim = c(ylim_lo, ylim_hi), ylab = metric, main = main,
    cex.names = 0.85, cex.axis = 0.85
  )
  graphics::grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1L)
  graphics::barplot(mat, beside = TRUE, col = cols, border = NA,
                    add = TRUE, names.arg = rep("", n_sc), axes = FALSE)
  if (!is.na(mcse_col)) {
    graphics::segments(bp, mat - err, bp, mat + err, col = "#111827", lwd = 1.2)
  }
  if (!is.na(ref_val)) {
    graphics::par(xpd = FALSE)
    graphics::abline(h = ref_val, lty = 2L, lwd = 1.5, col = "#DC2626")
    graphics::par(xpd = NA)
  }
  graphics::legend(
    x = max(bp) + 0.8, y = ylim_hi,
    legend = st_names, fill = cols, border = NA, bty = "n", cex = 0.75
  )

  invisible(x)
}

#' Multi-Panel Geometric Design Comparison Art Collage
#'
#' @description
#' Arranges multiple \code{agri_design} layouts side-by-side to visually teach
#' randomization restrictions, block shapes, and spatial balance.
#'
#' @param designs A non-empty list of \code{agri_design} objects.
#' @param titles Optional character vector of panel titles matching
#'   \code{designs}.
#' @param show_shapes Logical; draw geometric treatment shapes (default
#'   \code{TRUE}).
#'
#' @return Invisibly returns \code{designs}.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6)
#' d1 <- design_crd(fld, trt, seed = 1)
#' d2 <- design_rcbd(fld, trt, orientation = "compact", seed = 2)
#' d3 <- design_latin_square(fld, trt, seed = 3)
#' plot_design_comparison_art(list(CRD = d1, RCBD = d2, LatinSquare = d3))
#' @export
plot_design_comparison_art <- function(designs, titles = NULL, show_shapes = TRUE) {
  if (!is.list(designs) || length(designs) == 0L ||
      !all(vapply(designs, inherits, logical(1L), "agri_design"))) {
    stop("`designs` must be a non-empty list of `agri_design` objects.", call. = FALSE)
  }
  k <- length(designs)
  if (is.null(titles)) {
    titles <- names(designs)
    if (is.null(titles) || any(!nzchar(titles))) {
      titles <- vapply(designs, function(d) toupper(d$design_type), character(1L))
    }
  }
  ncols_grid <- ceiling(sqrt(k))
  nrows_grid <- ceiling(k / ncols_grid)

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mfrow = c(nrows_grid, ncols_grid))
  for (i in seq_len(k)) {
    plot_field_layout(designs[[i]], show_shapes = show_shapes, main = titles[i])
  }
  invisible(designs)
}

#' Convert AgriDesignBench Objects into ggplot2 Graphics
#'
#' @description
#' Optional adapter that converts an \code{agri_design}, \code{agri_trial_data},
#' or \code{agri_benchmark} object into a customizable \pkg{ggplot2} graphic
#' when \pkg{ggplot2} is installed.
#'
#' @param x An \code{agri_design}, \code{agri_trial_data}, or
#'   \code{agri_benchmark} object.
#' @param layer Spatial column for \code{agri_trial_data} heatmaps: \code{"y"},
#'   \code{"trend"}, \code{"error"}, or \code{"treatment"}.
#' @param metric Benchmark metric column when \code{x} is an
#'   \code{agri_benchmark} object.
#'
#' @return A \code{ggplot} object.
#'
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   fld <- create_field_grid(6, 6)
#'   des <- design_rcbd(fld, 6, orientation = "compact", seed = 1)
#'   to_ggplot(des)
#' }
#' @export
to_ggplot <- function(x, layer = "treatment", metric = "rmse") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is optional and not installed. Run install.packages('ggplot2').",
         call. = FALSE)
  }
  if (inherits(x, "agri_design") || inherits(x, "agri_trial_data")) {
    df <- if (inherits(x, "agri_trial_data")) x$data else x$layout
    des <- if (inherits(x, "agri_trial_data")) x$design else x
    fill_var <- if (layer %in% names(df)) layer else "treatment"
    aes_map <- do.call(ggplot2::aes, list(
      x = quote(col), y = quote(row), fill = as.name(fill_var), label = quote(treatment)
    ))
    p <- ggplot2::ggplot(df, aes_map) +
      ggplot2::geom_tile(color = "white", linewidth = 0.6) +
      ggplot2::scale_y_reverse(breaks = seq_len(des$field$nrows)) +
      ggplot2::scale_x_continuous(breaks = seq_len(des$field$ncols)) +
      ggplot2::coord_equal() +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::labs(
        title = sprintf("%s (%s)", toupper(des$design_type), fill_var),
        x = "Column", y = "Row"
      )
    if (is.numeric(df[[fill_var]])) {
      p <- p + ggplot2::scale_fill_viridis_c(na.value = "grey90")
    } else {
      p <- p + ggplot2::geom_text(size = 3.0)
    }
    return(p)
  }
  if (inherits(x, "agri_benchmark")) {
    df <- x$summary[!is.na(x$summary[[metric]]), , drop = FALSE]
    aes_b <- do.call(ggplot2::aes, list(
      x = quote(scenario), y = as.name(metric), fill = quote(strategy)
    ))
    return(
      ggplot2::ggplot(df, aes_b) +
        ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.72) +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::labs(title = sprintf("Benchmark: %s", metric), x = "Scenario", y = metric)
    )
  }
  stop("Unsupported object class for `to_ggplot()`.", call. = FALSE)
}

#' @rdname plot_field_layout
#' @export
plot.agri_design <- function(x, ...) {
  plot_field_layout(x, ...)
}

#' @rdname plot_field_surface
#' @param which Display type for \code{agri_trial_data}: \code{"layout"} or
#'   \code{"surface"}.
#' @export
plot.agri_trial_data <- function(x, which = c("layout", "surface"), ...) {
  which <- match.arg(which)
  if (which == "layout") {
    plot_field_layout(x, ...)
  } else {
    plot_field_surface(x, ...)
  }
}

#' @rdname plot_covariance_heatmap
#' @export
plot.agri_cov <- function(x, ...) {
  plot_covariance_heatmap(x, ...)
}

#' @rdname plot_benchmark_metrics
#' @export
plot.agri_benchmark <- function(x, ...) {
  plot_benchmark_metrics(x, ...)
}
