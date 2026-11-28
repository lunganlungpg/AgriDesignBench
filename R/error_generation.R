#' Validate a Spatial Covariance Matrix
#'
#' @description
#' Verifies that a numeric matrix \code{Sigma} satisfies mathematical symmetry,
#' positive diagonal entries, strict positive definiteness, and acceptable
#' numerical conditioning.
#'
#' @details
#' Never repairs non-positive-definite matrices silently. If asymmetry exceeds
#' \code{tol_sym} or the smallest eigenvalue is \eqn{\le \text{tol\_pd} \cdot
#' \lambda_{\max}}, an informative error is raised. When numerical conditioning
#' exceeds \code{max_cond}, an explicit warning is issued.
#'
#' @param Sigma Numeric square matrix of dimension \eqn{N \times N}.
#' @param tol_sym Relative symmetry tolerance (default \code{1e-10}).
#' @param tol_pd Relative minimum eigenvalue threshold (default \code{1e-12}).
#' @param max_cond Condition number threshold triggering a warning (default \code{1e10}).
#' @param warn_ill_conditioned Logical; if \code{TRUE} (default), warns when
#'   \eqn{\kappa(\Sigma) > \text{max\_cond}}.
#'
#' @return A list containing \code{is_valid}, \code{Sigma} (exact symmetrized
#'   copy within \code{tol_sym}), \code{min_eigenvalue}, \code{max_eigenvalue},
#'   and \code{condition_number}.
#'
#' @examples
#' S <- diag(4)
#' validate_covariance_matrix(S)
#' @export
validate_covariance_matrix <- function(Sigma,
                                       tol_sym = 1e-10,
                                       tol_pd = 1e-12,
                                       max_cond = 1e10,
                                       warn_ill_conditioned = TRUE) {
  if (!is.matrix(Sigma) || !is.numeric(Sigma) || nrow(Sigma) != ncol(Sigma) ||
      nrow(Sigma) < 1L || any(!is.finite(Sigma))) {
    stop("`Sigma` must be a finite numeric square matrix.", call. = FALSE)
  }
  scale_s <- max(1, max(abs(Sigma)))
  asym <- max(abs(Sigma - t(Sigma)))
  if (asym > tol_sym * scale_s) {
    stop(sprintf("Covariance matrix is not symmetric (max |S - S^T| = %.3e).", asym),
         call. = FALSE)
  }
  Sigma_sym <- 0.5 * (Sigma + t(Sigma))
  if (any(diag(Sigma_sym) <= 0)) {
    stop("Covariance matrix diagonal entries (plot variances) must be strictly positive.",
         call. = FALSE)
  }

  ev <- eigen(Sigma_sym, symmetric = TRUE, only.values = TRUE)$values
  ev_max <- max(ev)
  ev_min <- min(ev)
  if (ev_min <= tol_pd * ev_max) {
    stop(sprintf(
      paste0("Covariance matrix is not positive definite (min eigenvalue = %.3e, ",
             "max = %.3e). Check spatial range parameters or add a positive nugget."),
      ev_min, ev_max
    ), call. = FALSE)
  }
  cond_num <- ev_max / ev_min
  if (isTRUE(warn_ill_conditioned) && cond_num > max_cond) {
    warning(sprintf(
      "Spatial covariance matrix is ill-conditioned (kappa = %.3e > %.3e); consider increasing nugget.",
      cond_num, max_cond
    ), call. = FALSE)
  }

  list(
    is_valid = TRUE,
    Sigma = Sigma_sym,
    min_eigenvalue = ev_min,
    max_eigenvalue = ev_max,
    condition_number = cond_num
  )
}

#' Build a Validated Spatial Error Covariance Specification
#'
#' @description
#' Constructs and validates an \eqn{N \times N} spatial covariance matrix
#' \eqn{\Sigma} for an \code{agri_field} across eight parameterized error
#' structures, supporting physical plot spacing, nugget effects, and
#' plot-level heteroscedasticity.
#'
#' @details
#' Stationary correlation matrices are strictly parameterized with unit diagonal:
#' \deqn{\Sigma = D_{\sigma} \big[(1 - \psi) R(\theta) + \psi I_N\big] D_{\sigma},}
#' where \eqn{\psi \in [0, 1)} is the nugget variance ratio and
#' \eqn{D_\sigma = \mathrm{diag}(\sigma_1, \dots, \sigma_N)} (\eqn{\sigma_p = \sqrt{\sigma^2}}
#' under homoscedasticity). Supported error structures:
#' \itemize{
#'   \item \code{"independent"}: i.i.d. diagonal covariance \eqn{R = I_N}.
#'   \item \code{"ar1_row"}: AR(1) correlation along columns within each row,
#'     \eqn{R_{ab} = \mathbf{1}(r_a = r_b)\,\rho_{\mathrm{col}}^{|c_a - c_b|}}.
#'   \item \code{"ar1_col"}: AR(1) correlation along rows within each column,
#'     \eqn{R_{ab} = \mathbf{1}(c_a = c_b)\,\rho_{\mathrm{row}}^{|r_a - r_b|}}.
#'   \item \code{"ar1xar1"}: separable row-column AR(1),
#'     \eqn{R_{ab} = \rho_{\mathrm{row}}^{|r_a - r_b|} \rho_{\mathrm{col}}^{|c_a - c_b|}}.
#'   \item \code{"exp"}: isotropic exponential \eqn{\exp(-d_{ab} / \phi)}.
#'   \item \code{"gaus"}: isotropic Gaussian \eqn{\exp(-(d_{ab} / \phi)^2)}.
#'   \item \code{"anisotropic"}: geometric anisotropic exponential/Gaussian via
#'     rotation \eqn{Q(\theta)} and major/minor ranges \eqn{(\phi_1, \phi_2)}.
#'   \item \code{"nonstationary"}: guaranteed positive-definite Paciorek & Schervish
#'     (2006) nonstationary kernel with spatially varying local anisotropy tensors
#'     \eqn{\Sigma_{\mathrm{loc}}(\mathbf{s}_p)} and optional spatially varying
#'     plot standard deviations.
#' }
#'
#' @param field An \code{agri_field} object.
#' @param error_type Character name of covariance structure.
#' @param sigma2 Positive scalar marginal variance (ignored if \code{plot_sd}
#'   is supplied explicitly; default \code{1.0}).
#' @param nugget Nugget variance fraction \eqn{\psi \in [0, 1)} (default \code{0.0}).
#' @param params Named list of covariance parameters (e.g., \code{rho_row},
#'   \code{rho_col}, \code{range}, \code{range_major}, \code{range_minor},
#'   \code{angle}, \code{kernel}, \code{ns_grad}, \code{hetero_strength}).
#' @param plot_sd Optional positive numeric vector of length \code{field$n_plots}
#'   specifying plot-specific marginal standard deviations (heteroscedasticity).
#'
#' @return An S3 object of class \code{"agri_cov"} containing \code{Sigma},
#'   \code{R_corr}, \code{cholesky_upper} (\eqn{U^T U = \Sigma}), \code{validation},
#'   \code{error_type}, \code{sigma2}, \code{nugget}, \code{plot_sd}, and \code{params}.
#'
#' @references
#' Gilmour, A. R., Cullis, B. R., & Verbyla, A. P. (1997). Accounting for natural
#' and extraneous variation in the analysis of field experiments. \emph{Journal
#' of Agricultural, Biological, and Environmental Statistics}, 2(3), 269-293.
#'
#' Paciorek, C. J., & Schervish, M. J. (2006). Spatial modelling using a new class
#' of nonstationary covariance functions. \emph{Environmetrics}, 17(5), 483-506.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' cov_ar <- build_covariance_matrix(fld, "ar1xar1", sigma2 = 1, nugget = 0.2,
#'                                   params = list(rho_row = 0.7, rho_col = 0.5))
#' dim(cov_ar$Sigma)
#' @export
build_covariance_matrix <- function(field,
                                    error_type = c("independent", "ar1_row", "ar1_col",
                                                   "ar1xar1", "exp", "gaus",
                                                   "anisotropic", "nonstationary"),
                                    sigma2 = 1.0,
                                    nugget = 0.0,
                                    params = list(),
                                    plot_sd = NULL) {
  if (!inherits(field, "agri_field")) {
    stop("`field` must be an `agri_field` object.", call. = FALSE)
  }
  error_type <- match.arg(error_type)

  if (!is.numeric(sigma2) || length(sigma2) != 1L || is.na(sigma2) || sigma2 <= 0) {
    stop("`sigma2` must be a strictly positive finite scalar.", call. = FALSE)
  }
  if (!is.numeric(nugget) || length(nugget) != 1L || is.na(nugget) ||
      nugget < 0 || nugget >= 1) {
    stop("`nugget` must lie in [0, 1).", call. = FALSE)
  }

  n <- field$n_plots
  r <- field$plots$row
  c_idx <- field$plots$col
  xp <- field$plots$x
  yp <- field$plots$y
  xn <- field$plots$x_norm
  yn <- field$plots$y_norm

  get_par <- function(nm, def) if (!is.null(params[[nm]])) params[[nm]] else def

  if (is.null(plot_sd)) {
    het_strength <- get_par("hetero_strength", 0.0)
    if (!is.numeric(het_strength) || length(het_strength) != 1L || het_strength < 0) {
      stop("`params$hetero_strength` must be non-negative.", call. = FALSE)
    }
    if (het_strength > 0) {
      het_axis <- get_par("hetero_axis", "row")
      coord <- if (het_axis == "row") xn else if (het_axis == "col") yn else 0.5 * (xn + yn)
      raw_sd <- exp(0.5 * het_strength * coord)
      # Normalize mean variance across plots to sigma2 so total noise scale stays comparable
      plot_sd <- sqrt(sigma2) * raw_sd / sqrt(mean(raw_sd^2))
    } else {
      plot_sd <- rep(sqrt(sigma2), n)
    }
  } else {
    if (!is.numeric(plot_sd) || length(plot_sd) != n || any(!is.finite(plot_sd)) ||
        any(plot_sd <= 0)) {
      stop("`plot_sd` must be a vector of strictly positive numbers of length `field$n_plots`.",
           call. = FALSE)
    }
    plot_sd <- as.numeric(plot_sd)
  }

  R_mat <- switch(
    error_type,
    independent = diag(n),
    ar1_row = {
      rho_c <- get_par("rho_col", get_par("rho", 0.6))
      if (!is.numeric(rho_c) || length(rho_c) != 1L || abs(rho_c) >= 1) {
        stop("`rho_col` for ar1_row must satisfy |rho_col| < 1.", call. = FALSE)
      }
      same_r <- outer(r, r, "==")
      dc <- abs(outer(c_idx, c_idx, "-"))
      ifelse(same_r, rho_c^dc, 0)
    },
    ar1_col = {
      rho_r <- get_par("rho_row", get_par("rho", 0.6))
      if (!is.numeric(rho_r) || length(rho_r) != 1L || abs(rho_r) >= 1) {
        stop("`rho_row` for ar1_col must satisfy |rho_row| < 1.", call. = FALSE)
      }
      same_c <- outer(c_idx, c_idx, "==")
      dr <- abs(outer(r, r, "-"))
      ifelse(same_c, rho_r^dr, 0)
    },
    ar1xar1 = {
      rho_r <- get_par("rho_row", 0.6)
      rho_c <- get_par("rho_col", 0.6)
      if (!is.numeric(rho_r) || !is.numeric(rho_c) ||
          abs(rho_r) >= 1 || abs(rho_c) >= 1) {
        stop("`rho_row` and `rho_col` must satisfy |rho| < 1.", call. = FALSE)
      }
      dr <- abs(outer(r, r, "-"))
      dc <- abs(outer(c_idx, c_idx, "-"))
      (rho_r^dr) * (rho_c^dc)
    },
    exp = {
      phi <- get_par("range", 2.0)
      if (!is.numeric(phi) || length(phi) != 1L || phi <= 0) {
        stop("Spatial `range` must be strictly positive.", call. = FALSE)
      }
      dmat <- sqrt(outer(xp, xp, "-")^2 + outer(yp, yp, "-")^2)
      exp(-dmat / phi)
    },
    gaus = {
      phi <- get_par("range", 2.0)
      if (!is.numeric(phi) || length(phi) != 1L || phi <= 0) {
        stop("Spatial `range` must be strictly positive.", call. = FALSE)
      }
      d2 <- outer(xp, xp, "-")^2 + outer(yp, yp, "-")^2
      exp(-d2 / (phi^2))
    },
    anisotropic = {
      phi1 <- get_par("range_major", 3.0)
      phi2 <- get_par("range_minor", 1.0)
      theta <- get_par("angle", pi / 4)
      kern <- get_par("kernel", "exp")
      if (phi1 <= 0 || phi2 <= 0) {
        stop("`range_major` and `range_minor` must be strictly positive.", call. = FALSE)
      }
      if (!(kern %in% c("exp", "gaus"))) {
        stop("Anisotropic `kernel` must be 'exp' or 'gaus'.", call. = FALSE)
      }
      dx <- outer(xp, xp, "-")
      dy <- outer(yp, yp, "-")
      u <- cos(theta) * dx + sin(theta) * dy
      v <- -sin(theta) * dx + cos(theta) * dy
      d2_aniso <- (u / phi1)^2 + (v / phi2)^2
      if (kern == "exp") exp(-sqrt(d2_aniso)) else exp(-d2_aniso)
    },
    nonstationary = {
      # Paciorek & Schervish (2006) SPD nonstationary kernel with spatially varying local tensors
      phi0 <- get_par("range_base", 2.0)
      ratio <- get_par("aniso_ratio", 0.5)
      ns_grad <- get_par("ns_grad", 0.6)
      theta0 <- get_par("angle_base", 0.0)
      theta_grad <- get_par("angle_grad", pi / 3)
      kern <- get_par("kernel", "exp")
      if (phi0 <= 0 || ratio <= 0) {
        stop("`range_base` and `aniso_ratio` must be strictly positive.", call. = FALSE)
      }
      if (!(kern %in% c("exp", "gaus"))) {
        stop("Nonstationary `kernel` must be 'exp' or 'gaus'.", call. = FALSE)
      }

      tensors <- get_par("local_tensors", NULL)
      if (is.null(tensors)) {
        tensors <- array(0, dim = c(2L, 2L, n))
        for (p in seq_len(n)) {
          phi1_p <- phi0 * exp(ns_grad * xn[p])
          phi2_p <- ratio * phi0 * exp(-0.5 * ns_grad * yn[p])
          th_p <- theta0 + theta_grad * yn[p]
          ct <- cos(th_p)
          st <- sin(th_p)
          Q <- matrix(c(ct, st, -st, ct), nrow = 2L, ncol = 2L)
          tensors[, , p] <- Q %*% diag(c(phi1_p^2, phi2_p^2), nrow = 2L) %*% t(Q)
        }
      } else {
        if (!is.array(tensors) || !identical(dim(tensors), c(2L, 2L, n))) {
          stop("`local_tensors` must be an array of dim c(2, 2, n_plots).", call. = FALSE)
        }
      }

      det_quarter <- numeric(n)
      for (p in seq_len(n)) {
        d_p <- det(tensors[, , p])
        if (d_p <= 0) stop("Every local tensor must be positive definite.", call. = FALSE)
        det_quarter[p] <- d_p^0.25
      }

      R_ns <- diag(1, n)
      if (n >= 2L) {
        for (a in seq_len(n - 1L)) {
          Sa <- tensors[, , a]
          xa <- xp[a]
          ya <- yp[a]
          for (b in seq(a + 1L, n)) {
            S_mid <- 0.5 * (Sa + tensors[, , b])
            det_mid <- S_mid[1L, 1L] * S_mid[2L, 2L] - S_mid[1L, 2L] * S_mid[2L, 1L]
            inv_mid <- matrix(c(S_mid[2L, 2L], -S_mid[1L, 2L],
                                -S_mid[2L, 1L], S_mid[1L, 1L]), 2L, 2L) / det_mid
            ds <- c(xa - xp[b], ya - yp[b])
            q_ab <- as.numeric(crossprod(ds, inv_mid %*% ds))
            pref <- det_quarter[a] * det_quarter[b] / sqrt(det_mid)
            kval <- if (kern == "exp") exp(-sqrt(max(0, q_ab))) else exp(-max(0, q_ab))
            val <- pref * kval
            R_ns[a, b] <- val
            R_ns[b, a] <- val
          }
        }
      }
      R_ns
    }
  )

  R_corr <- (1 - nugget) * R_mat + nugget * diag(n)
  diag(R_corr) <- 1.0
  Sigma <- outer(plot_sd, plot_sd) * R_corr

  val <- validate_covariance_matrix(Sigma)
  U_chol <- chol(val$Sigma)

  structure(
    list(
      Sigma = val$Sigma,
      R_corr = 0.5 * (R_corr + t(R_corr)),
      cholesky_upper = U_chol,
      validation = val,
      error_type = error_type,
      sigma2 = sigma2,
      nugget = nugget,
      plot_sd = plot_sd,
      params = params,
      n_plots = n
    ),
    class = "agri_cov"
  )
}

#' Simulate Spatially Correlated and Non-Normal Field Errors
#'
#' @description
#' Generates \code{n_sim} realizations of random plot errors
#' \eqn{\boldsymbol{\varepsilon} \sim (\mathbf{0}, \Sigma)} using the Cholesky
#' factorization \eqn{\Sigma = U^T U} (\eqn{\boldsymbol{\varepsilon} = U^T \mathbf{z}}),
#' supporting Gaussian and standardized unit-variance non-normal innovations.
#'
#' @param cov_spec An \code{agri_cov} object returned by
#'   \code{\link{build_covariance_matrix}}.
#' @param n_sim Positive integer number of error vector realizations (default \code{1L}).
#' @param distribution Innovation distribution: \code{"gaussian"} (default),
#'   \code{"student_t"} (heavy-tailed, requires \code{df > 2}),
#'   \code{"gamma_skewed"} (right-skewed, zero-mean unit-variance), or
#'   \code{"contaminated"} (scale-contaminated normal mixture).
#' @param dist_params Named list of distribution parameters (\code{df},
#'   \code{shape}, \code{prop}, \code{sd_out}).
#' @param seed Optional integer seed or L'Ecuyer-CMRG RNG vector.
#'
#' @return If \code{n_sim == 1L}, a numeric vector of length \eqn{N}; if
#'   \code{n_sim > 1L}, an \eqn{N \times n_{\mathrm{sim}}} numeric matrix whose
#'   columns are independent realizations.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' cov_obj <- build_covariance_matrix(fld, "ar1xar1", params = list(rho_row = 0.7, rho_col = 0.5))
#' err <- simulate_spatial_errors(cov_obj, n_sim = 5, seed = 42)
#' dim(err)
#' @export
simulate_spatial_errors <- function(cov_spec,
                                    n_sim = 1L,
                                    distribution = c("gaussian", "student_t",
                                                     "gamma_skewed", "contaminated"),
                                    dist_params = list(),
                                    seed = NULL) {
  if (!inherits(cov_spec, "agri_cov")) {
    stop("`cov_spec` must be an `agri_cov` object from `build_covariance_matrix()`.",
         call. = FALSE)
  }
  distribution <- match.arg(distribution)
  if (!is.numeric(n_sim) || length(n_sim) != 1L || n_sim < 1 || n_sim != floor(n_sim)) {
    stop("`n_sim` must be a positive integer.", call. = FALSE)
  }
  n_sim <- as.integer(n_sim)
  n <- cov_spec$n_plots
  tot <- n * n_sim

  get_dpar <- function(nm, def) if (!is.null(dist_params[[nm]])) dist_params[[nm]] else def

  Z_mat <- with_reproducible_seed(seed, {
    z_vec <- switch(
      distribution,
      gaussian = stats::rnorm(tot),
      student_t = {
        df <- get_dpar("df", 5)
        if (!is.numeric(df) || df <= 2) {
          stop("Student-t errors require `df > 2` for finite variance.", call. = FALSE)
        }
        stats::rt(tot, df = df) * sqrt((df - 2) / df)
      },
      gamma_skewed = {
        sh <- get_dpar("shape", 4)
        if (!is.numeric(sh) || sh <= 0) {
          stop("Gamma innovations require `shape > 0`.", call. = FALSE)
        }
        (stats::rgamma(tot, shape = sh, rate = 1) - sh) / sqrt(sh)
      },
      contaminated = {
        prop <- get_dpar("prop", 0.1)
        sd_out <- get_dpar("sd_out", 4.0)
        if (prop < 0 || prop > 0.5 || sd_out <= 0) {
          stop("Invalid contaminated mixture parameters (`prop` in [0, 0.5], `sd_out` > 0).",
               call. = FALSE)
        }
        is_out <- stats::rbinom(tot, 1L, prop) == 1L
        raw_z <- ifelse(is_out, stats::rnorm(tot, sd = sd_out), stats::rnorm(tot, sd = 1))
        var_scale <- (1 - prop) + prop * (sd_out^2)
        raw_z / sqrt(var_scale)
      }
    )
    matrix(z_vec, nrow = n, ncol = n_sim)
  })

  # Sigma = U^T U => Cov(U^T Z) = U^T U = Sigma
  E_mat <- crossprod(cov_spec$cholesky_upper, Z_mat)
  if (n_sim == 1L) {
    return(as.numeric(E_mat[, 1L]))
  }
  E_mat
}
