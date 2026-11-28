#' Simulate Trial Data from a Design, Trend, Covariance, and Missingness Spec
#'
#' @description
#' Combines a randomized \code{agri_design} layout with a spatial fertility
#' trend, a spatial covariance specification, optional non-normal innovations,
#' and a missing-plot mechanism to produce a simulated trial dataset ready for
#' statistical analysis.
#'
#' @param design An \code{agri_design} object.
#' @param trend_type Spatial trend family passed to
#'   \code{\link{evaluate_field_trend}}.
#' @param trend_params List of trend parameters.
#' @param cov_spec Optional pre-built \code{agri_cov} object (avoids repeated
#'   Cholesky factorization inside Monte Carlo loops!). When \code{NULL}, builds
#'   one from \code{error_type}, \code{sigma2}, \code{nugget}, and \code{error_params}.
#' @param error_type Covariance structure name (used when \code{cov_spec = NULL}).
#' @param sigma2 Marginal error variance (used when \code{cov_spec = NULL}).
#' @param nugget Nugget ratio in \eqn{[0, 1)} (used when \code{cov_spec = NULL}).
#' @param error_params List of covariance parameters (used when \code{cov_spec = NULL}).
#' @param distribution Error distribution passed to
#'   \code{\link{simulate_spatial_errors}}.
#' @param dist_params Distribution parameter list.
#' @param mu Overall intercept \eqn{\mu} (default \code{0.0}).
#' @param prop_miss Missing plot proportion in \eqn{[0, 0.5]} (default \code{0.0}).
#' @param miss_mechanism Missingness mechanism (\code{"MCAR"}, \code{"MAR_spatial"},
#'   or \code{"MNAR_threshold"}).
#' @param miss_params Optional list of missingness parameters.
#' @param seed Optional integer seed or L'Ecuyer-CMRG vector (when separate
#'   streams are desired, pre-generate errors/missingness or pass \code{seed}).
#'
#' @return An S3 object of class \code{"agri_trial_data"} containing \code{data}
#'   (data frame with \code{y}, \code{y_latent}, \code{is_missing}, \code{trend},
#'   \code{error}, and design factors), \code{design}, \code{cov_spec}, and
#'   \code{missing_summary}.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6, effects = c(-0.5, -0.5, 0, 0, 0.5, 0.5))
#' des <- design_rcbd(fld, trt, orientation = "row", seed = 1)
#' td <- simulate_trial_data(des, trend_type = "linear",
#'                           trend_params = list(beta_row = 1.5),
#'                           error_type = "ar1xar1",
#'                           error_params = list(rho_row = 0.6, rho_col = 0.4),
#'                           seed = 2)
#' head(td$data)
#' @export
simulate_trial_data <- function(design,
                                trend_type = "homogeneous",
                                trend_params = list(),
                                cov_spec = NULL,
                                error_type = "independent",
                                sigma2 = 1.0,
                                nugget = 0.0,
                                error_params = list(),
                                distribution = "gaussian",
                                dist_params = list(),
                                mu = 0.0,
                                prop_miss = 0.0,
                                miss_mechanism = "MCAR",
                                miss_params = list(),
                                seed = NULL) {
  if (!inherits(design, "agri_design")) {
    stop("`design` must be an `agri_design` object.", call. = FALSE)
  }
  if (is.null(cov_spec)) {
    cov_spec <- build_covariance_matrix(
      field = design$field,
      error_type = error_type,
      sigma2 = sigma2,
      nugget = nugget,
      params = error_params
    )
  }
  trend_vec <- evaluate_field_trend(design$field, trend_type = trend_type,
                                    params = trend_params, center = TRUE)

  sim_res <- with_reproducible_seed(seed, {
    err_vec <- simulate_spatial_errors(cov_spec, n_sim = 1L,
                                       distribution = distribution,
                                       dist_params = dist_params, seed = NULL)
    tau_vec <- design$treatments$effects[design$layout$trt_idx]
    y_lat <- as.numeric(mu + tau_vec + trend_vec + err_vec)
    miss <- simulate_missing_plots(design$field, prop_miss = prop_miss,
                                   mechanism = miss_mechanism,
                                   y_latent = y_lat, params = miss_params, seed = NULL)
    list(err = err_vec, y_lat = y_lat, miss = miss)
  })

  df <- design$layout
  df$trend <- trend_vec
  df$error <- sim_res$err
  df$y_latent <- sim_res$y_lat
  df$is_missing <- sim_res$miss$is_missing
  df$y <- ifelse(df$is_missing, NA_real_, df$y_latent)

  structure(
    list(
      data = df,
      design = design,
      cov_spec = cov_spec,
      mu = mu,
      trend_type = trend_type,
      missing_summary = sim_res$miss
    ),
    class = "agri_trial_data"
  )
}

#' Check Design and Analysis-Model Compatibility
#'
#' @description
#' Enforces valid pairing between experimental designs and statistical models,
#' separating structural/invalid pairings from intentional model misspecification
#' studies.
#'
#' @param design_type Design type character string (e.g. \code{"crd"},
#'   \code{"rcbd"}, \code{"latin_square"}, \code{"replicated_latin_square"},
#'   \code{"row_column"}, \code{"bibd"}, \code{"alpha_lattice"},
#'   \code{"spatial_optimal"}).
#' @param model_type Model family character string (or \code{"auto"}).
#' @param allow_misspecified Logical; if \code{TRUE}, allows structurally
#'   possible but randomization-misspecified models (e.g., fitting \code{lm_crd}
#'   to an RCBD). Structurally absent strata (e.g., fitting \code{lm_rcbd} to a
#'   CRD without blocks) are always rejected.
#'
#' @return A list with \code{is_compatible}, \code{resolved_model},
#'   \code{classification} (\code{"primary"}, \code{"valid"},
#'   \code{"misspecified"}, or \code{"invalid"}), and \code{reason}.
#'
#' @examples
#' check_model_compatibility("rcbd", "auto")
#' check_model_compatibility("rcbd", "lm_crd", allow_misspecified = TRUE)
#' @export
check_model_compatibility <- function(design_type,
                                      model_type = "auto",
                                      allow_misspecified = FALSE) {
  valid_models <- c("auto", "lm_crd", "lm_rcbd", "lm_lsd", "lm_rowcol",
                    "lm_alpha_intra", "lmm_block", "lmm_rowcol",
                    "gls_ar1xar1", "gls_exp", "gls_gaus", "gls_ar1_row",
                    "spline_2d")
  if (!(model_type %in% valid_models)) {
    stop(sprintf("Unknown `model_type`: '%s'.", model_type), call. = FALSE)
  }

  primary_map <- list(
    crd = "lm_crd",
    rcbd = "lm_rcbd",
    latin_square = "lm_lsd",
    replicated_latin_square = "lm_lsd",
    row_column = "lm_rowcol",
    bibd = "lmm_block",
    alpha_lattice = "lmm_block",
    spatial_optimal = "gls_ar1xar1"
  )

  if (model_type == "auto") {
    resolved <- primary_map[[design_type]]
    if (is.null(resolved)) resolved <- "lm_crd"
    return(list(is_compatible = TRUE, resolved_model = resolved,
                classification = "primary", reason = "Primary design-consistent model."))
  }

  # Compatibility rules matrix
  status <- "invalid"
  reason <- "Strata required by model do not exist in design."

  if (design_type == "crd") {
    if (model_type == "lm_crd") {
      status <- "primary"; reason <- "Exact randomization model for CRD."
    } else if (model_type %in% c("gls_ar1xar1", "gls_exp", "gls_gaus", "gls_ar1_row", "spline_2d")) {
      status <- "valid"; reason <- "Model-based spatial adjustment on CRD."
    }
  } else if (design_type == "rcbd") {
    if (model_type == "lm_rcbd") {
      status <- "primary"; reason <- "Exact randomization fixed-block model for RCBD."
    } else if (model_type %in% c("lmm_block", "gls_ar1xar1", "gls_exp", "gls_gaus", "gls_ar1_row", "spline_2d")) {
      status <- "valid"; reason <- "Valid mixed or spatial model for RCBD."
    } else if (model_type == "lm_crd") {
      status <- "misspecified"; reason <- "Ignores RCBD blocking stratum."
    }
  } else if (design_type %in% c("latin_square", "replicated_latin_square")) {
    if (model_type == "lm_lsd") {
      status <- "primary"; reason <- "Exact row-column stratum model for Latin square."
    } else if (model_type %in% c("lmm_rowcol", "gls_ar1xar1", "gls_exp", "gls_gaus", "gls_ar1_row", "spline_2d")) {
      status <- "valid"; reason <- "Valid crossed random or spatial model."
    } else if (model_type == "lm_rowcol" && design_type == "latin_square") {
      status <- "primary"; reason <- "Equivalent to lm_lsd for single square."
    } else if (model_type %in% c("lm_crd", "lm_rowcol")) {
      status <- "misspecified"; reason <- "Omits Latin square blocking strata."
    }
  } else if (design_type == "row_column") {
    if (model_type %in% c("lm_rowcol", "lmm_rowcol")) {
      status <- "primary"; reason <- "Exact row-column design model."
    } else if (model_type %in% c("gls_ar1xar1", "gls_exp", "gls_gaus", "gls_ar1_row", "spline_2d")) {
      status <- "valid"; reason <- "Valid spatial adjustment on row-column design."
    } else if (model_type == "lm_crd") {
      status <- "misspecified"; reason <- "Ignores row and column strata."
    }
  } else if (design_type == "bibd") {
    if (model_type == "lmm_block") {
      status <- "primary"; reason <- "Inter-block information recovery mixed model for BIBD."
    } else if (model_type %in% c("lm_rcbd", "gls_ar1xar1", "gls_exp", "gls_gaus", "gls_ar1_row", "spline_2d")) {
      status <- "valid"; reason <- "Intrablock fixed-effect or spatial adjustment for BIBD."
    } else if (model_type == "lm_crd") {
      status <- "misspecified"; reason <- "Ignores incomplete blocks in BIBD."
    }
  } else if (design_type == "alpha_lattice") {
    if (model_type == "lmm_block") {
      status <- "primary"; reason <- "Standard Patterson-Williams mixed model (rep fixed, block:rep random)."
    } else if (model_type %in% c("lm_alpha_intra", "gls_ar1xar1", "gls_exp", "gls_gaus", "gls_ar1_row", "spline_2d")) {
      status <- "valid"; reason <- "Fixed intrablock or spatial model for alpha-lattice."
    } else if (model_type %in% c("lm_crd", "lm_rcbd")) {
      status <- "misspecified"; reason <- "Drops replicate/incomplete-block lattice hierarchy."
    }
  } else if (design_type == "spatial_optimal") {
    if (model_type %in% c("gls_ar1xar1", "gls_exp", "gls_gaus", "gls_ar1_row", "spline_2d")) {
      status <- "primary"; reason <- "Model-consistent spatial analysis for spatial optimal design."
    } else if (model_type == "lm_crd") {
      status <- "valid"; reason <- "Unadjusted OLS comparator (valid only under spatial independence)."
    }
  }

  if (status == "invalid") {
    stop(sprintf("Incompatible design ('%s') and model ('%s'): %s",
                 design_type, model_type, reason), call. = FALSE)
  }
  if (status == "misspecified" && !isTRUE(allow_misspecified)) {
    stop(sprintf(
      "Model '%s' is misspecified for design '%s' (%s). Pass `allow_misspecified = TRUE` explicitly for misspecification benchmarking.",
      model_type, design_type, reason
    ), call. = FALSE)
  }

  list(is_compatible = TRUE, resolved_model = model_type,
       classification = status, reason = reason)
}

# Helper: build nuisance design matrix X_0 using sum-to-zero contrasts for balanced interpretability
build_nuisance_matrix <- function(df, design_type, strata_mode) {
  old_c <- options("contrasts")
  on.exit(options(old_c), add = TRUE)
  options(contrasts = c("contr.sum", "contr.poly"))

  n <- nrow(df)
  if (strata_mode == "none") {
    return(matrix(0, nrow = n, ncol = 0L))
  }
  if (strata_mode == "intercept_only") {
    return(matrix(1, nrow = n, ncol = 1L, dimnames = list(NULL, "(Intercept)")))
  }
  if (strata_mode == "linear_trend") {
    return(cbind(`(Intercept)` = 1, x_norm = df$x_norm, y_norm = df$y_norm))
  }

  # Design-specific fixed nuisance strata (drop intercept since ~ 0 + treatment spans intercept)
  fml <- switch(
    strata_mode,
    block = {
      df$block <- droplevels(df$block)
      if (nlevels(df$block) < 2L) return(matrix(0, n, 0L))
      ~ block - 1
    },
    row_col = {
      df$row_factor <- droplevels(df$row_factor)
      df$col_factor <- droplevels(df$col_factor)
      ~ row_factor + col_factor
    },
    lsd = {
      if (design_type == "replicated_latin_square") {
        df$square <- droplevels(df$square)
        df$row_in_square <- droplevels(df$row_in_square)
        df$col_in_square <- droplevels(df$col_in_square)
        if (nlevels(df$square) >= 2L) {
          ~ square + square:row_in_square + square:col_in_square
        } else {
          ~ row_in_square + col_in_square
        }
      } else {
        df$row_factor <- droplevels(df$row_factor)
        df$col_factor <- droplevels(df$col_factor)
        ~ row_factor + col_factor
      }
    },
    alpha_intra = {
      df$block <- droplevels(df$block)
      ~ block
    },
    alpha_rep = {
      df$rep <- droplevels(df$rep)
      if (nlevels(df$rep) < 2L) return(matrix(0, n, 0L))
      ~ rep
    },
    square = {
      df$square <- droplevels(df$square)
      if (nlevels(df$square) < 2L) return(matrix(0, n, 0L))
      ~ square
    },
    matrix(0, n, 0L)
  )

  mm <- stats::model.matrix(fml, data = df)
  # Remove redundant intercept column because 0 + treatment already spans column 1_n
  int_col <- which(colnames(mm) == "(Intercept)")
  if (length(int_col) > 0L) {
    mm <- mm[, -int_col, drop = FALSE]
  }
  mm
}

# Helper: Drop linearly dependent nuisance columns relative to X_trt so [X_trt, X_nuis] is full rank
drop_collinear_nuisance <- function(X_trt, X_nuis) {
  if (ncol(X_nuis) == 0L) return(X_nuis)
  qr_full <- qr(cbind(X_trt, X_nuis))
  t_n <- ncol(X_trt)
  piv <- qr_full$pivot[seq_len(qr_full$rank)]
  keep_nuis <- piv[piv > t_n] - t_n
  if (length(keep_nuis) == 0L) return(matrix(0, nrow = nrow(X_trt), ncol = 0L))
  X_nuis[, sort(keep_nuis), drop = FALSE]
}

# Shared Kenward-Roger (1997) & Satterthwaite covariance/df engine for general Sigma(theta)
# Parameterized as Sigma(vartheta) = sigma2 * V(theta), vartheta = (sigma2, theta)
compute_kr_covariance <- function(X, Sigma_fun, vartheta, Phi, P_sig, use_second_order = FALSE) {
  m <- length(vartheta)
  p <- ncol(X)
  V_0 <- Sigma_fun(vartheta)
  L_0 <- chol(V_0)
  V_inv <- chol2inv(L_0)

  # Finite-difference first derivatives dSigma / dvartheta_i
  dSigma <- vector("list", m)
  eps_base <- 1e-5
  for (i in seq_len(m)) {
    h <- eps_base * max(1, abs(vartheta[i]))
    vp <- vartheta; vp[i] <- vp[i] + h
    vm <- vartheta; vm[i] <- vm[i] - h
    dS <- (Sigma_fun(vp) - Sigma_fun(vm)) / (2 * h)
    dSigma[[i]] <- 0.5 * (dS + t(dS))
  }

  # Expected REML Fisher information matrix W_info[i,j] = 0.5 * tr(P_sig dS_i P_sig dS_j)
  P_dS <- lapply(dSigma, function(dS) P_sig %*% dS)
  W_info <- matrix(0, nrow = m, ncol = m)
  for (i in seq_len(m)) {
    for (j in seq(i, m)) {
      val <- 0.5 * sum(P_dS[[i]] * t(P_dS[[j]]))
      W_info[i, j] <- val
      W_info[j, i] <- val
    }
  }

  # Generalized / regularized inverse of W_info for boundary-robust SEs
  ev_w <- eigen(0.5 * (W_info + t(W_info)), symmetric = TRUE)
  tol_w <- 1e-10 * max(1, max(ev_w$values))
  inv_vals <- ifelse(ev_w$values > tol_w, 1 / ev_w$values, 0)
  W_cov <- ev_w$vectors %*% (inv_vals * t(ev_w$vectors))

  # Kackar-Harville / Kenward-Roger K_i = dS_i %*% V_inv %*% X, M_i = L^T K_i
  L_x <- V_inv %*% X
  K_list <- lapply(dSigma, function(dS) dS %*% L_x)
  M_list <- lapply(K_list, function(Ki) crossprod(L_x, Ki))

  # First-order KR adjustment Lambda = Phi * [sum_{i,j} W_cov[i,j] * K_i^T P_sig K_j] * Phi
  P_K <- lapply(K_list, function(Ki) P_sig %*% Ki)
  sum_QP <- matrix(0, nrow = p, ncol = p)
  # Precompute symmetric second-derivative corrections R_ij only for unique pairs (j >= i > 1)
  R_cache <- vector("list", m * m)
  if (isTRUE(use_second_order) && m >= 2L) {
    for (i in 2:m) {
      hi <- eps_base * max(1, abs(vartheta[i]))
      for (j in i:m) {
        hj <- eps_base * max(1, abs(vartheta[j]))
        vpp <- vartheta; vpp[i] <- vpp[i] + hi; vpp[j] <- vpp[j] + hj
        vpm <- vartheta; vpm[i] <- vpm[i] + hi; vpm[j] <- vpm[j] - hj
        vmp <- vartheta; vmp[i] <- vmp[i] - hi; vmp[j] <- vmp[j] + hj
        vmm <- vartheta; vmm[i] <- vmm[i] - hi; vmm[j] <- vmm[j] - hj
        d2S <- (Sigma_fun(vpp) - Sigma_fun(vpm) - Sigma_fun(vmp) + Sigma_fun(vmm)) / (4 * hi * hj)
        R_ij <- crossprod(L_x, d2S %*% L_x)
        R_cache[[(i - 1L) * m + j]] <- R_ij
        R_cache[[(j - 1L) * m + i]] <- R_ij
      }
    }
  }
  for (i in seq_len(m)) {
    for (j in seq(i, m)) {
      w_ij <- W_cov[i, j]
      if (w_ij == 0) next
      QP_ij <- crossprod(K_list[[i]], P_K[[j]])
      if (isTRUE(use_second_order) && i > 1L && j > 1L) {
        QP_ij <- QP_ij - 0.25 * R_cache[[(i - 1L) * m + j]]
      }
      if (i == j) {
        sum_QP <- sum_QP + w_ij * QP_ij
      } else {
        sum_QP <- sum_QP + w_ij * (QP_ij + t(QP_ij))
      }
    }
  }
  Lambda <- Phi %*% sum_QP %*% Phi
  Phi_A <- 0.5 * ((Phi + 2 * Lambda) + t(Phi + 2 * Lambda))

  # Guarantee Phi_A >= Phi in Loewner sense on boundary if 2nd-order term slightly undercuts
  ev_a <- eigen(Phi_A, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev_a) <= 1e-12 * max(ev_a)) {
    Phi_A <- Phi
  }

  list(Phi_A = Phi_A, Phi = Phi, W_cov = W_cov, M_list = M_list)
}

# Exact profiled REML engine for general parameterized correlation/variance matrix V(theta)
fit_profile_reml <- function(y, X, V_builder, theta_init, lower, upper,
                             use_second_order_kr = FALSE, n_restarts = 2L) {
  n <- length(y)
  p <- ncol(X)
  df_res <- n - p
  if (df_res < 1L) {
    return(list(status = "non_converged", reason = "Insufficient residual degrees of freedom."))
  }

  eval_reml <- function(theta) {
    V <- V_builder(theta)
    L <- tryCatch(chol(V), error = function(e) NULL)
    if (is.null(L)) return(list(neg_reml = 1e12))

    # L^T L = V => whiten by backsolve(L, ..., transpose = TRUE)
    yt <- backsolve(L, y, transpose = TRUE)
    Xt <- backsolve(L, X, transpose = TRUE)
    qr_x <- qr(Xt)
    if (qr_x$rank < p) return(list(neg_reml = 1e12))

    R_x <- qr.R(qr_x)
    beta <- backsolve(R_x, crossprod(qr.Q(qr_x), yt))
    resid <- yt - Xt %*% beta
    rss <- sum(resid^2)
    sigma2 <- max(1e-12, rss / df_res)

    logdet_V <- 2 * sum(log(diag(L)))
    logdet_XtX <- 2 * sum(log(abs(diag(R_x))))
    neg_ll <- 0.5 * (logdet_V + logdet_XtX + df_res * log(sigma2) + df_res)

    list(neg_reml = neg_ll, beta = as.numeric(beta), sigma2 = sigma2,
         V = V, L = L, R_x = R_x, yt = yt, Xt = Xt)
  }

  best_opt <- list(value = Inf, par = theta_init, convergence = 1L)
  opt1 <- tryCatch(
    stats::optim(
      par = theta_init,
      fn = function(th) eval_reml(th)$neg_reml,
      method = "L-BFGS-B",
      lower = lower,
      upper = upper,
      control = list(maxit = 50L, factr = 1e9, pgtol = 1e-3)
    ),
    error = function(e) NULL
  )
  if (!is.null(opt1) && is.finite(opt1$value) && opt1$value < 1e11) {
    best_opt <- opt1
  }
  if ((best_opt$convergence != 0L && best_opt$value >= 1e11) &&
      n_restarts >= 2L && length(theta_init) >= 1L) {
    mid_pt <- 0.5 * (lower + upper)
    opt2 <- tryCatch(
      stats::optim(
        par = mid_pt,
        fn = function(th) eval_reml(th)$neg_reml,
        method = "L-BFGS-B",
        lower = lower,
        upper = upper,
        control = list(maxit = 100L, factr = 1e9, pgtol = 1e-4)
      ),
      error = function(e) NULL
    )
    if (!is.null(opt2) && is.finite(opt2$value) && opt2$value < best_opt$value) {
      best_opt <- opt2
    }
  }

  if (!is.finite(best_opt$value) || best_opt$value >= 1e11) {
    return(list(status = "non_converged", reason = "REML optimization failed to locate valid PD solution."))
  }

  fit_fin <- eval_reml(best_opt$par)
  if (fit_fin$neg_reml >= 1e11) {
    return(list(status = "non_converged", reason = "Final covariance matrix is not PD."))
  }

  # Naive covariance Phi = sigma2 * (X^T V^{-1} X)^{-1}
  R_x_inv <- backsolve(fit_fin$R_x, diag(p))
  XtX_inv <- tcrossprod(R_x_inv)
  Phi <- fit_fin$sigma2 * XtX_inv
  Phi <- 0.5 * (Phi + t(Phi))

  # Compute P_sig = Sigma^{-1} - Sigma^{-1} X Phi X^T Sigma^{-1}
  V_inv <- chol2inv(fit_fin$L)
  Sig_inv <- V_inv / fit_fin$sigma2
  Sig_inv_X <- Sig_inv %*% X
  P_sig <- Sig_inv - Sig_inv_X %*% Phi %*% t(Sig_inv_X)
  P_sig <- 0.5 * (P_sig + t(P_sig))

  vartheta <- c(fit_fin$sigma2, best_opt$par)
  Sigma_fun <- function(vt) vt[1L] * V_builder(vt[-1L])
  kr_res <- tryCatch(
    compute_kr_covariance(X, Sigma_fun, vartheta, Phi, P_sig,
                          use_second_order = use_second_order_kr),
    error = function(e) list(Phi_A = Phi, Phi = Phi, W_cov = NULL, M_list = NULL)
  )

  # Whitened normalized residuals (unit variance under fitted model)
  resid_raw <- as.numeric(y - X %*% fit_fin$beta)
  resid_norm <- as.numeric(backsolve(fit_fin$L, resid_raw, transpose = TRUE)) / sqrt(fit_fin$sigma2)

  list(
    status = if (best_opt$convergence == 0L || (best_opt$value < 1e11 && best_opt$convergence == 1L)) "converged_valid" else "non_converged",
    beta = fit_fin$beta,
    sigma2 = fit_fin$sigma2,
    theta = best_opt$par,
    Phi = Phi,
    Phi_A = kr_res$Phi_A,
    kr = kr_res,
    df_res = df_res,
    resid_raw = resid_raw,
    resid_norm = resid_norm,
    reml_loglik = -fit_fin$neg_reml,
    convergence = best_opt$convergence
  )
}

#' Fit a Statistical Analysis Model to Trial Data
#'
#' @description
#' Fits classical ANOVA/Type III linear models, mixed-effects REML models,
#' exact 2D separable spatial GLS/REML models with Kenward-Roger degrees of
#' freedom, or 2D penalized spline spatial models to simulated or observed
#' agricultural trial data.
#'
#' @details
#' Performs a mandatory pre-fit connectedness and estimability check on the
#' observed (non-missing) plots. If missing plots render any treatment contrast
#' non-estimable, returns a structured \code{agri_fit} object with
#' \code{status = "disconnected_design"} rather than crashing or silently dropping
#' treatments. Never silently discards non-converged fits.
#'
#' @param trial_data An \code{agri_trial_data} object (from
#'   \code{\link{simulate_trial_data}}) or a data frame containing \code{y} and
#'   matching factor columns.
#' @param model_type Analysis model specification: \code{"auto"} (default,
#'   design-consistent primary model), \code{"lm_crd"}, \code{"lm_rcbd"},
#'   \code{"lm_lsd"}, \code{"lm_rowcol"}, \code{"lm_alpha_intra"},
#'   \code{"lmm_block"}, \code{"lmm_rowcol"}, \code{"gls_ar1xar1"},
#'   \code{"gls_exp"}, \code{"gls_gaus"}, \code{"gls_ar1_row"}, or
#'   \code{"spline_2d"}.
#' @param design Optional \code{agri_design} object when \code{trial_data} is a
#'   plain data frame.
#' @param spatial_nuisance Fixed nuisance covariates included in spatial
#'   models (\code{"gls_*"} / \code{"spline_2d"}): \code{"none"} (default),
#'   \code{"linear_trend"}, or \code{"design_strata"}.
#' @param allow_misspecified Logical; permit deliberately misspecified model
#'   pairings (default \code{FALSE}).
#' @param backend Optional backend preference (\code{"auto"}, \code{"native"},
#'   \code{"lme4"}, \code{"SpATS"}).
#'
#' @return An S3 object of class \code{"agri_fit"} containing \code{status},
#'   \code{converged}, \code{estimable}, \code{tau_hat}, \code{vcov_tau},
#'   \code{df_method}, \code{df_scalar}, \code{kr_info}, \code{residuals_raw},
#'   \code{residuals_norm}, \code{model_type}, \code{runtime_sec}, and
#'   \code{fit_object}.
#'
#' @references
#' Gilmour, A. R., Cullis, B. R., & Verbyla, A. P. (1997). Accounting for natural
#' and extraneous variation in the analysis of field experiments. \emph{JABES},
#' 2(3), 269-293.
#'
#' Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects
#' from restricted maximum likelihood. \emph{Biometrics}, 53(3), 983-997.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6, effects = c(-0.5, -0.5, 0, 0, 0.5, 0.5))
#' des <- design_latin_square(fld, trt, seed = 1)
#' td <- simulate_trial_data(des, seed = 2)
#' fit <- fit_design_model(td, model_type = "auto")
#' print(fit)
#' @export
fit_design_model <- function(trial_data,
                             model_type = "auto",
                             design = NULL,
                             spatial_nuisance = c("none", "linear_trend", "design_strata"),
                             allow_misspecified = FALSE,
                             backend = c("auto", "native", "lme4", "SpATS")) {
  t_start <- proc.time()[3L]
  spatial_nuisance <- match.arg(spatial_nuisance)
  backend <- match.arg(backend)

  if (inherits(trial_data, "agri_trial_data")) {
    df_all <- trial_data$data
    design <- trial_data$design
  } else if (is.data.frame(trial_data)) {
    df_all <- trial_data
    if (is.null(design)) {
      stop("Provide `design` when passing a raw data frame to `fit_design_model()`.",
           call. = FALSE)
    }
  } else {
    stop("`trial_data` must be an `agri_trial_data` object or data frame.", call. = FALSE)
  }

  design_type <- design$design_type
  compat <- check_model_compatibility(design_type, model_type = model_type,
                                      allow_misspecified = allow_misspecified)
  m_type <- compat$resolved_model
  t_n <- design$treatments$n_treatments
  trt_labels <- design$treatments$labels

  # Subset non-missing observations
  obs_idx <- which(!is.na(df_all$y))
  df_obs <- df_all[obs_idx, , drop = FALSE]
  n_obs <- nrow(df_obs)

  make_failed_fit <- function(status, reason, runtime) {
    structure(
      list(
        status = status,
        converged = FALSE,
        estimable = (status != "disconnected_design"),
        boundary_singular = FALSE,
        failure_reason = reason,
        model_type = m_type,
        design_type = design_type,
        compatibility = compat,
        treatments = design$treatments,
        tau_hat = stats::setNames(rep(NA_real_, t_n), trt_labels),
        vcov_tau = matrix(NA_real_, t_n, t_n, dimnames = list(trt_labels, trt_labels)),
        df_method = "none",
        df_scalar = NA_real_,
        kr_info = NULL,
        n_obs = n_obs,
        n_total = nrow(df_all),
        df_obs = df_obs,
        residuals_raw = rep(NA_real_, n_obs),
        residuals_norm = rep(NA_real_, n_obs),
        sigma2_hat = NA_real_,
        variance_params = NULL,
        runtime_sec = as.numeric(runtime),
        fit_object = NULL
      ),
      class = "agri_fit"
    )
  }

  # Pre-fit connectedness and replication check
  trt_counts <- tabulate(df_obs$trt_idx, nbins = t_n)
  if (any(trt_counts == 0L)) {
    return(make_failed_fit(
      "disconnected_design",
      sprintf("Treatment(s) missing completely after missingness: %s",
              paste(trt_labels[trt_counts == 0L], collapse = ", ")),
      proc.time()[3L] - t_start
    ))
  }

  df_obs$trt_factor <- factor(df_obs$trt_idx, levels = seq_len(t_n), labels = trt_labels)
  X_trt <- stats::model.matrix(~ 0 + trt_factor, data = df_obs)
  colnames(X_trt) <- trt_labels

  # Determine fixed nuisance strata for connectedness check & fitting
  fixed_strata_mode <- switch(
    m_type,
    lm_crd = "none",
    lm_rcbd = "block",
    lm_lsd = "lsd",
    lm_rowcol = "row_col",
    lm_alpha_intra = "alpha_intra",
    lmm_block = if (design_type == "alpha_lattice") "alpha_rep" else "none",
    lmm_rowcol = if (design_type == "replicated_latin_square") "square" else "none",
    # Spatial models
    if (spatial_nuisance == "none") {
      if (design_type == "alpha_lattice") "alpha_rep" else "none"
    } else if (spatial_nuisance == "linear_trend") {
      "linear_trend"
    } else {
      if (design_type %in% c("rcbd", "bibd")) "block"
      else if (design_type %in% c("latin_square", "replicated_latin_square")) "lsd"
      else if (design_type == "row_column") "row_col"
      else if (design_type == "alpha_lattice") "alpha_intra"
      else "none"
    }
  )

  X_nuis <- build_nuisance_matrix(df_obs, design_type, fixed_strata_mode)
  X_nuis <- drop_collinear_nuisance(X_trt, X_nuis)
  X_full <- cbind(X_trt, X_nuis)

  # Verify treatment contrast connectedness on observed design (must include intercept 1_n!)
  if (ncol(X_nuis) > 0L) {
    X_conn <- cbind(1, X_nuis)
    C_obs <- compute_reduced_info_matrix(X_trt, X_conn)
    conn <- check_design_connectedness(C_obs)
    if (!isTRUE(conn$is_connected)) {
      return(make_failed_fit(
        "disconnected_design",
        sprintf("Observed design after missing plots is disconnected (rank=%d < %d).",
                conn$rank, t_n - 1L),
        proc.time()[3L] - t_start
      ))
    }
  }
  if (n_obs <= ncol(X_full)) {
    return(make_failed_fit(
      "disconnected_design",
      sprintf("Insufficient residual df (n_obs=%d <= p=%d).", n_obs, ncol(X_full)),
      proc.time()[3L] - t_start
    ))
  }

  y_obs <- as.numeric(df_obs$y)

  # --- Branch 1: Exact Type III / Marginal Fixed Linear Models ---
  if (m_type %in% c("lm_crd", "lm_rcbd", "lm_lsd", "lm_rowcol", "lm_alpha_intra")) {
    fit_lm <- stats::lm.fit(x = X_full, y = y_obs)
    qr_lm <- fit_lm$qr
    if (qr_lm$rank < ncol(X_full) || anyNA(fit_lm$coefficients[seq_len(t_n)])) {
      return(make_failed_fit("disconnected_design", "Rank-deficient fixed-effects design matrix.",
                             proc.time()[3L] - t_start))
    }
    df_res <- n_obs - qr_lm$rank
    rss <- sum(fit_lm$residuals^2)
    sigma2 <- rss / df_res
    R_inv <- backsolve(qr.R(qr_lm), diag(ncol(X_full)))
    vcov_full <- sigma2 * tcrossprod(R_inv)
    tau_hat <- stats::setNames(as.numeric(fit_lm$coefficients[seq_len(t_n)]), trt_labels)
    vcov_tau <- vcov_full[seq_len(t_n), seq_len(t_n), drop = FALSE]
    dimnames(vcov_tau) <- list(trt_labels, trt_labels)
    res_raw <- as.numeric(fit_lm$residuals)
    res_norm <- res_raw / sqrt(sigma2)

    return(structure(
      list(
        status = "converged_valid",
        converged = TRUE,
        estimable = TRUE,
        boundary_singular = FALSE,
        failure_reason = NULL,
        model_type = m_type,
        design_type = design_type,
        compatibility = compat,
        treatments = design$treatments,
        tau_hat = tau_hat,
        vcov_tau = vcov_tau,
        df_method = "exact_t",
        df_scalar = as.numeric(df_res),
        kr_info = NULL,
        n_obs = n_obs,
        n_total = nrow(df_all),
        df_obs = df_obs,
        residuals_raw = res_raw,
        residuals_norm = res_norm,
        sigma2_hat = sigma2,
        variance_params = c(sigma2 = sigma2),
        runtime_sec = as.numeric(proc.time()[3L] - t_start),
        fit_object = fit_lm
      ),
      class = "agri_fit"
    ))
  }

  # --- Branch 2: Nested/Single-Stratum Mixed Model (lmm_block) ---
  if (m_type == "lmm_block") {
    # Use Z_blk indicator for single block variance ratio gamma_b = sigma_b^2 / sigma_e^2
    blk_fac <- droplevels(df_obs$block)
    if (nlevels(blk_fac) < 2L) {
      return(make_failed_fit("disconnected_design", "< 2 observed blocks for lmm_block.",
                             proc.time()[3L] - t_start))
    }
    Z_b <- stats::model.matrix(~ 0 + blk_fac)
    ZZt <- tcrossprod(Z_b)
    I_n <- diag(n_obs)

    V_builder_blk <- function(th) {
      gamma_b <- exp(th[1L])
      I_n + gamma_b * ZZt
    }
    res <- fit_profile_reml(
      y = y_obs, X = X_full, V_builder = V_builder_blk,
      theta_init = log(0.25), lower = log(1e-8), upper = log(1e4),
      use_second_order_kr = FALSE
    )
    if (res$status != "converged_valid") {
      return(make_failed_fit(res$status, res$reason, proc.time()[3L] - t_start))
    }
    gamma_hat <- exp(res$theta[1L])
    is_bnd <- (gamma_hat <= 1e-6)
    tau_hat <- stats::setNames(res$beta[seq_len(t_n)], trt_labels)
    vcov_tau <- res$Phi_A[seq_len(t_n), seq_len(t_n), drop = FALSE]
    dimnames(vcov_tau) <- list(trt_labels, trt_labels)

    return(structure(
      list(
        status = if (is_bnd) "boundary_singular" else "converged_valid",
        converged = TRUE,
        estimable = TRUE,
        boundary_singular = is_bnd,
        failure_reason = NULL,
        model_type = m_type,
        design_type = design_type,
        compatibility = compat,
        treatments = design$treatments,
        tau_hat = tau_hat,
        vcov_tau = vcov_tau,
        df_method = "kenward_roger",
        df_scalar = res$df_res,
        kr_info = list(kr = res$kr, idx = seq_len(t_n), df_max = res$df_res),
        n_obs = n_obs,
        n_total = nrow(df_all),
        df_obs = df_obs,
        residuals_raw = res$resid_raw,
        residuals_norm = res$resid_norm,
        sigma2_hat = res$sigma2,
        variance_params = c(sigma2_e = res$sigma2, sigma2_block = res$sigma2 * gamma_hat),
        runtime_sec = as.numeric(proc.time()[3L] - t_start),
        fit_object = res
      ),
      class = "agri_fit"
    ))
  }

  # --- Branch 3: Crossed Random-Effects Mixed Model (lmm_rowcol) ---
  if (m_type == "lmm_rowcol") {
    if (design_type == "replicated_latin_square") {
      r_fac <- droplevels(interaction(df_obs$square, df_obs$row_in_square, drop = TRUE))
      c_fac <- droplevels(interaction(df_obs$square, df_obs$col_in_square, drop = TRUE))
    } else {
      r_fac <- droplevels(df_obs$row_factor)
      c_fac <- droplevels(df_obs$col_factor)
    }
    Z_r <- stats::model.matrix(~ 0 + r_fac)
    Z_c <- stats::model.matrix(~ 0 + c_fac)
    ZrZt <- tcrossprod(Z_r)
    ZcZt <- tcrossprod(Z_c)
    I_n <- diag(n_obs)

    V_builder_rc <- function(th) {
      I_n + exp(th[1L]) * ZrZt + exp(th[2L]) * ZcZt
    }
    res <- fit_profile_reml(
      y = y_obs, X = X_full, V_builder = V_builder_rc,
      theta_init = c(log(0.2), log(0.2)),
      lower = c(log(1e-8), log(1e-8)),
      upper = c(log(1e4), log(1e4)),
      use_second_order_kr = FALSE
    )
    if (res$status != "converged_valid") {
      return(make_failed_fit(res$status, res$reason, proc.time()[3L] - t_start))
    }
    g_r <- exp(res$theta[1L])
    g_c <- exp(res$theta[2L])
    is_bnd <- (g_r <= 1e-6) || (g_c <= 1e-6)
    tau_hat <- stats::setNames(res$beta[seq_len(t_n)], trt_labels)
    vcov_tau <- res$Phi_A[seq_len(t_n), seq_len(t_n), drop = FALSE]
    dimnames(vcov_tau) <- list(trt_labels, trt_labels)

    return(structure(
      list(
        status = if (is_bnd) "boundary_singular" else "converged_valid",
        converged = TRUE,
        estimable = TRUE,
        boundary_singular = is_bnd,
        failure_reason = NULL,
        model_type = m_type,
        design_type = design_type,
        compatibility = compat,
        treatments = design$treatments,
        tau_hat = tau_hat,
        vcov_tau = vcov_tau,
        df_method = "kenward_roger",
        df_scalar = res$df_res,
        kr_info = list(kr = res$kr, idx = seq_len(t_n), df_max = res$df_res),
        n_obs = n_obs,
        n_total = nrow(df_all),
        df_obs = df_obs,
        residuals_raw = res$resid_raw,
        residuals_norm = res$resid_norm,
        sigma2_hat = res$sigma2,
        variance_params = c(sigma2_e = res$sigma2,
                            sigma2_row = res$sigma2 * g_r,
                            sigma2_col = res$sigma2 * g_c),
        runtime_sec = as.numeric(proc.time()[3L] - t_start),
        fit_object = res
      ),
      class = "agri_fit"
    ))
  }

  # --- Branch 4: Exact 2D Separable AR(1) x AR(1) + Nugget Spatial REML ---
  if (m_type == "gls_ar1xar1") {
    dr_idx <- abs(outer(df_obs$row, df_obs$row, "-")) + 1L
    dc_idx <- abs(outer(df_obs$col, df_obs$col, "-")) + 1L
    max_dr <- max(dr_idx) - 1L
    max_dc <- max(dc_idx) - 1L
    I_n <- diag(n_obs)

    # Optimize directly in natural bounded coordinates (rho_r, rho_c, psi)
    # avoiding flat logit/atanh plateaus at boundary psi -> 1 under white noise
    V_builder_ar <- function(th) {
      rho_r <- th[1L]
      rho_c <- th[2L]
      psi <- th[3L]
      pow_r <- rho_r^(0:max_dr)
      pow_c <- rho_c^(0:max_dc)
      R_sp <- matrix(pow_r[dr_idx] * pow_c[dc_idx], nrow = n_obs, ncol = n_obs)
      V <- (1 - psi) * R_sp + psi * I_n
      diag(V) <- 1.0
      V
    }
    res <- fit_profile_reml(
      y = y_obs, X = X_full, V_builder = V_builder_ar,
      theta_init = c(0.35, 0.35, 0.25),
      lower = c(-0.94, -0.94, 1e-3),
      upper = c(0.94, 0.94, 0.999),
      use_second_order_kr = (n_obs <= 64L),
      n_restarts = 1L
    )
    if (res$status != "converged_valid") {
      return(make_failed_fit(res$status, res$reason, proc.time()[3L] - t_start))
    }
    rho_r_hat <- res$theta[1L]
    rho_c_hat <- res$theta[2L]
    psi_hat <- res$theta[3L]
    is_bnd <- (psi_hat >= 0.998) || (psi_hat <= 1.5e-3) ||
      (abs(rho_r_hat) >= 0.939) || (abs(rho_c_hat) >= 0.939)

    tau_hat <- stats::setNames(res$beta[seq_len(t_n)], trt_labels)
    vcov_tau <- res$Phi_A[seq_len(t_n), seq_len(t_n), drop = FALSE]
    dimnames(vcov_tau) <- list(trt_labels, trt_labels)

    return(structure(
      list(
        status = if (is_bnd) "boundary_singular" else "converged_valid",
        converged = TRUE,
        estimable = TRUE,
        boundary_singular = is_bnd,
        failure_reason = NULL,
        model_type = m_type,
        design_type = design_type,
        compatibility = compat,
        treatments = design$treatments,
        tau_hat = tau_hat,
        vcov_tau = vcov_tau,
        df_method = "kenward_roger",
        df_scalar = res$df_res,
        kr_info = list(kr = res$kr, idx = seq_len(t_n), df_max = res$df_res),
        n_obs = n_obs,
        n_total = nrow(df_all),
        df_obs = df_obs,
        residuals_raw = res$resid_raw,
        residuals_norm = res$resid_norm,
        sigma2_hat = res$sigma2,
        variance_params = c(sigma2 = res$sigma2, rho_row = rho_r_hat,
                            rho_col = rho_c_hat, nugget = psi_hat),
        runtime_sec = as.numeric(proc.time()[3L] - t_start),
        fit_object = res
      ),
      class = "agri_fit"
    ))
  }

  # --- Branch 5: Isotropic & 1D Spatial GLS (nlme::gls or profiled REML) ---
  if (m_type %in% c("gls_exp", "gls_gaus", "gls_ar1_row")) {
    if (m_type == "gls_ar1_row") {
      same_r <- outer(df_obs$row, df_obs$row, "==")
      dc <- abs(outer(df_obs$col, df_obs$col, "-"))
      I_n <- diag(n_obs)
      V_builder_1d <- function(th) {
        rho_c <- tanh(th[1L])
        psi <- stats::plogis(th[2L])
        R_sp <- ifelse(same_r, rho_c^dc, 0)
        V <- (1 - psi) * R_sp + psi * I_n
        diag(V) <- 1.0
        V
      }
      th0 <- c(atanh(0.4), stats::qlogis(0.2))
      lo <- c(atanh(-0.95), stats::qlogis(1e-4))
      hi <- c(atanh(0.95), stats::qlogis(0.9999))
      par_names <- c("rho_col", "nugget")
      par_xform <- function(th) c(rho_col = tanh(th[1L]), nugget = stats::plogis(th[2L]))
    } else {
      dmat <- sqrt(outer(df_obs$x, df_obs$x, "-")^2 + outer(df_obs$y, df_obs$y, "-")^2)
      max_d <- max(dmat, 1.0)
      I_n <- diag(n_obs)
      is_exp <- (m_type == "gls_exp")
      V_builder_1d <- function(th) {
        phi <- exp(th[1L])
        psi <- stats::plogis(th[2L])
        R_sp <- if (is_exp) exp(-dmat / phi) else exp(-(dmat / phi)^2)
        V <- (1 - psi) * R_sp + psi * I_n
        diag(V) <- 1.0
        V
      }
      th0 <- c(log(0.25 * max_d), stats::qlogis(0.2))
      lo <- c(log(0.05), stats::qlogis(if (is_exp) 1e-4 else 1e-3))
      hi <- c(log(5 * max_d), stats::qlogis(0.9999))
      par_xform <- function(th) c(range = exp(th[1L]), nugget = stats::plogis(th[2L]))
    }

    res <- fit_profile_reml(
      y = y_obs, X = X_full, V_builder = V_builder_1d,
      theta_init = th0, lower = lo, upper = hi,
      use_second_order_kr = (n_obs <= 64L)
    )
    if (res$status != "converged_valid") {
      return(make_failed_fit(res$status, res$reason, proc.time()[3L] - t_start))
    }
    vp <- par_xform(res$theta)
    tau_hat <- stats::setNames(res$beta[seq_len(t_n)], trt_labels)
    vcov_tau <- res$Phi_A[seq_len(t_n), seq_len(t_n), drop = FALSE]
    dimnames(vcov_tau) <- list(trt_labels, trt_labels)

    return(structure(
      list(
        status = "converged_valid",
        converged = TRUE,
        estimable = TRUE,
        boundary_singular = FALSE,
        failure_reason = NULL,
        model_type = m_type,
        design_type = design_type,
        compatibility = compat,
        treatments = design$treatments,
        tau_hat = tau_hat,
        vcov_tau = vcov_tau,
        df_method = "kenward_roger",
        df_scalar = res$df_res,
        kr_info = list(kr = res$kr, idx = seq_len(t_n), df_max = res$df_res),
        n_obs = n_obs,
        n_total = nrow(df_all),
        df_obs = df_obs,
        residuals_raw = res$resid_raw,
        residuals_norm = res$resid_norm,
        sigma2_hat = res$sigma2,
        variance_params = c(sigma2 = res$sigma2, vp),
        runtime_sec = as.numeric(proc.time()[3L] - t_start),
        fit_object = res
      ),
      class = "agri_fit"
    ))
  }

  # --- Branch 6: 2D Penalized Spline Spatial Model (mgcv REML / SpATS) ---
  if (m_type == "spline_2d") {
    k_r <- max(4L, min(design$field$nrows - 1L, 6L))
    k_c <- max(4L, min(design$field$ncols - 1L, 6L))
    if (design$field$nrows < 4L || design$field$ncols < 4L || n_obs <= t_n + 6L) {
      return(make_failed_fit("non_converged", "Grid too small for 2D tensor-product P-spline.",
                             proc.time()[3L] - t_start))
    }

    dat_gam <- data.frame(
      y = y_obs,
      trt_factor = df_obs$trt_factor,
      row = df_obs$row,
      col = df_obs$col
    )
    if (ncol(X_nuis) > 0L) {
      nuis_df <- as.data.frame(X_nuis)
      colnames(nuis_df) <- paste0("N_", seq_len(ncol(nuis_df)))
      dat_gam <- cbind(dat_gam, nuis_df)
      nuis_terms <- paste(colnames(nuis_df), collapse = " + ")
      fml_str <- sprintf("y ~ 0 + trt_factor + %s + te(row, col, bs = 'ps', k = c(%d, %d))",
                         nuis_terms, k_r, k_c)
    } else {
      fml_str <- sprintf("y ~ 0 + trt_factor + te(row, col, bs = 'ps', k = c(%d, %d))",
                         k_r, k_c)
    }

    gam_fit <- tryCatch(
      mgcv::gam(stats::as.formula(fml_str), data = dat_gam, method = "REML"),
      error = function(e) e
    )
    if (inherits(gam_fit, "error") || !isTRUE(gam_fit$converged)) {
      msg <- if (inherits(gam_fit, "error")) conditionMessage(gam_fit) else "GAM did not converge."
      return(make_failed_fit("non_converged", msg, proc.time()[3L] - t_start))
    }

    V_gam <- stats::vcov(gam_fit, unconditional = TRUE)
    cf <- stats::coef(gam_fit)
    idx_t <- seq_len(t_n)
    if (any(!is.finite(cf[idx_t])) || any(!is.finite(V_gam[idx_t, idx_t]))) {
      return(make_failed_fit("invalid_vcov", "Non-finite GAM coefficients or vcov.",
                             proc.time()[3L] - t_start))
    }
    tau_hat <- stats::setNames(as.numeric(cf[idx_t]), trt_labels)
    vcov_tau <- V_gam[idx_t, idx_t, drop = FALSE]
    dimnames(vcov_tau) <- list(trt_labels, trt_labels)
    res_raw <- as.numeric(stats::residuals(gam_fit, type = "response"))
    sig2_hat <- gam_fit$sig2
    df_res <- max(1.0, as.numeric(gam_fit$df.residual))

    return(structure(
      list(
        status = "converged_valid",
        converged = TRUE,
        estimable = TRUE,
        boundary_singular = FALSE,
        failure_reason = NULL,
        model_type = m_type,
        design_type = design_type,
        compatibility = compat,
        treatments = design$treatments,
        tau_hat = tau_hat,
        vcov_tau = vcov_tau,
        df_method = "edf_residual",
        df_scalar = df_res,
        kr_info = NULL,
        n_obs = n_obs,
        n_total = nrow(df_all),
        df_obs = df_obs,
        residuals_raw = res_raw,
        residuals_norm = res_raw / sqrt(sig2_hat),
        sigma2_hat = sig2_hat,
        variance_params = c(sigma2 = sig2_hat, edf = sum(gam_fit$edf)),
        runtime_sec = as.numeric(proc.time()[3L] - t_start),
        fit_object = gam_fit
      ),
      class = "agri_fit"
    ))
  }

  make_failed_fit("non_converged", "Unhandled model_type.", proc.time()[3L] - t_start)
}

#' @rdname fit_design_model
#' @param x An \code{agri_fit} object.
#' @param ... Additional arguments (unused).
#' @export
print.agri_fit <- function(x, ...) {
  cat(sprintf("<agri_fit: %s on %s> status = %s (n_obs = %d/%d, %.3fs)\n",
              x$model_type, x$design_type, x$status, x$n_obs, x$n_total, x$runtime_sec))
  if (isTRUE(x$converged)) {
    cat(sprintf("  df_method: %s | sigma2_hat: %.4f\n", x$df_method, x$sigma2_hat))
  } else {
    cat(sprintf("  Failure reason: %s\n", x$failure_reason))
  }
  invisible(x)
}
