#' Statistical and Spatial Model Diagnostics
#'
#' @description
#' Evaluates residual assumptions and spatial structure for a fitted
#' \code{agri_fit} model, reporting Shapiro-Wilk normality, Brown-Forsythe
#' median-centered variance homogeneity across treatments, Rook-neighborhood
#' Moran's \emph{I} on both raw and whitened residuals, outlier flags, and an
#' empirical omnidirectional semivariogram.
#'
#' @param fit An \code{agri_fit} object from \code{\link{fit_design_model}}.
#'
#' @return A list containing \code{normality}, \code{homoscedasticity},
#'   \code{morans_i_raw}, \code{morans_i_norm}, \code{outliers}, and
#'   \code{semivariogram}.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6)
#' des <- design_rcbd(fld, trt, orientation = "row", seed = 1)
#' td <- simulate_trial_data(des, seed = 2)
#' fit <- fit_design_model(td)
#' diag_res <- diagnose_fit(fit)
#' diag_res$morans_i_raw
#' @export
diagnose_fit <- function(fit) {
  if (!inherits(fit, "agri_fit")) {
    stop("`fit` must be an `agri_fit` object.", call. = FALSE)
  }
  if (!isTRUE(fit$converged)) {
    return(list(status = fit$status, converged = FALSE))
  }

  r_raw <- fit$residuals_raw
  r_norm <- fit$residuals_norm
  df_obs <- fit$df_obs
  n <- length(r_raw)

  # 1. Normality (Shapiro-Wilk on normalized residuals)
  sw <- if (n >= 3L && n <= 5000L && stats::sd(r_norm) > 0) {
    stats::shapiro.test(r_norm)
  } else {
    list(statistic = NA_real_, p.value = NA_real_)
  }
  zc <- r_norm - mean(r_norm)
  s_z <- stats::sd(r_norm)
  skew <- if (s_z > 0) mean((zc / s_z)^3) else NA_real_
  kurt <- if (s_z > 0) mean((zc / s_z)^4) - 3 else NA_real_

  # 2. Homoscedasticity: Brown-Forsythe test across treatments
  bf_res <- tryCatch({
    grp <- droplevels(df_obs$trt_factor)
    z_vals <- abs(r_raw - stats::ave(r_raw, grp, FUN = stats::median))
    g_n <- tabulate(grp)
    g_m <- as.numeric(tapply(z_vals, grp, mean))
    ok_g <- g_n > 0L
    g_n <- g_n[ok_g]
    g_m <- g_m[ok_g]
    k_g <- length(g_n)
    n_tot <- length(z_vals)
    grand_m <- mean(z_vals)
    ss_between <- sum(g_n * (g_m - grand_m)^2)
    ss_within <- max(0, sum((z_vals - grand_m)^2) - ss_between)
    df1 <- k_g - 1L
    df2 <- n_tot - k_g
    f_val <- if (df1 > 0L && df2 > 0L && ss_within > 0) {
      (ss_between / df1) / (ss_within / df2)
    } else {
      NA_real_
    }
    p_val <- if (is.na(f_val)) NA_real_ else stats::pf(f_val, df1, df2, lower.tail = FALSE)
    list(f_stat = f_val, p_value = p_val)
  }, error = function(e) list(f_stat = NA_real_, p_value = NA_real_))

  # 3. Spatial autocorrelation: Rook Moran's I on observed coordinates
  compute_moran <- function(vals) {
    if (n < 4L || stats::sd(vals) == 0) {
      return(list(I = NA_real_, expected_I = NA_real_, z_stat = NA_real_, p_value = NA_real_))
    }
    dr <- abs(outer(df_obs$row, df_obs$row, "-"))
    dc <- abs(outer(df_obs$col, df_obs$col, "-"))
    W <- ifelse((dr + dc) == 1L, 1, 0)
    diag(W) <- 0
    S0 <- sum(W)
    if (S0 == 0) {
      return(list(I = NA_real_, expected_I = NA_real_, z_stat = NA_real_, p_value = NA_real_))
    }
    e <- vals - mean(vals)
    m2 <- sum(e^2)
    I_val <- (n / S0) * as.numeric(crossprod(e, W %*% e)) / m2
    E_I <- -1 / (n - 1)
    # Standard randomization variance formula for Moran's I
    S1 <- 0.5 * sum((W + t(W))^2)
    S2 <- sum((rowSums(W) + colSums(W))^2)
    k_kurt <- (sum(e^4) / n) / ((m2 / n)^2)
    num1 <- n * ((n^2 - 3 * n + 3) * S1 - n * S2 + 3 * S0^2)
    num2 <- k_kurt * ((n^2 - n) * S1 - 2 * n * S2 + 6 * S0^2)
    den <- (n - 1) * (n - 2) * (n - 3) * (S0^2)
    var_I <- (num1 - num2) / den - E_I^2
    z_val <- if (is.finite(var_I) && var_I > 0) (I_val - E_I) / sqrt(var_I) else NA_real_
    p_val <- if (is.finite(z_val)) 2 * stats::pnorm(-abs(z_val)) else NA_real_
    list(I = I_val, expected_I = E_I, z_stat = z_val, p_value = p_val)
  }

  moran_raw <- compute_moran(r_raw)
  moran_norm <- compute_moran(r_norm)

  # 4. Outliers
  outlier_idx <- which(abs(r_norm) > 2.5)

  # 5. Empirical binned semivariogram
  dmat <- sqrt(outer(df_obs$x, df_obs$x, "-")^2 + outer(df_obs$y, df_obs$y, "-")^2)
  ediff2 <- 0.5 * outer(r_raw, r_raw, "-")^2
  ut <- upper.tri(dmat)
  d_vec <- dmat[ut]
  g_vec <- ediff2[ut]
  n_bins <- min(8L, max(2L, length(unique(round(d_vec, 6)))))
  brks <- seq(0, max(d_vec) + 1e-8, length.out = n_bins + 1L)
  bins <- cut(d_vec, breaks = brks, include.lowest = TRUE)
  semivar <- data.frame(
    lag = tapply(d_vec, bins, mean),
    gamma = tapply(g_vec, bins, mean),
    n_pairs = as.integer(table(bins)),
    row.names = NULL
  )
  semivar <- semivar[semivar$n_pairs > 0L, , drop = FALSE]

  list(
    status = fit$status,
    converged = TRUE,
    normality = list(shapiro_w = unname(sw$statistic), shapiro_p = sw$p.value,
                     skewness = skew, excess_kurtosis = kurt),
    homoscedasticity = bf_res,
    morans_i_raw = moran_raw,
    morans_i_norm = moran_norm,
    outliers = list(n_outliers = length(outlier_idx), indices = outlier_idx),
    semivariogram = semivar
  )
}
