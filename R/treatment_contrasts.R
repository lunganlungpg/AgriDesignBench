#' Estimate Treatment Contrasts, Standard Errors, Confidence Intervals, and Tests
#'
#' @description
#' Computes point estimates, standard errors, Satterthwaite/Kenward-Roger (1997)
#' or exact degrees of freedom, confidence intervals, multiplicity-adjusted
#' p-values, and the global omnibus \eqn{F}-test from an \code{agri_fit} object.
#'
#' @param fit An \code{agri_fit} object returned by \code{\link{fit_design_model}}.
#' @param contrasts Either a contrast type string (\code{"pairwise"},
#'   \code{"control"}, \code{"helmert"}) or a numeric contrast matrix
#'   \eqn{\mathbf{K}} with \code{n_treatments} columns and zero row sums.
#' @param ref Reference treatment index or label when \code{contrasts = "control"}.
#' @param alpha Significance level in \eqn{(0, 1)} (default \code{0.05}).
#' @param p_adjust Multiplicity adjustment method passed to
#'   \code{stats::p.adjust} (\code{"holm"}, \code{"BH"}, \code{"bonferroni"},
#'   \code{"none"}).
#'
#' @return An S3 object of class \code{"agri_contrasts"} containing:
#' \describe{
#'   \item{status}{Fit status propagated from \code{fit}.}
#'   \item{converged}{Logical.}
#'   \item{table}{Data frame of contrast estimates, SEs, df, t-statistics,
#'     unadjusted and adjusted p-values, and \eqn{(1-\alpha)} confidence bounds.}
#'   \item{global_test}{List with \code{f_stat}, \code{df1}, \code{df2},
#'     \code{p_value} for \eqn{H_0: \tau_1 = \dots = \tau_t}.}
#'   \item{K}{Contrast matrix used.}
#' }
#'
#' @references
#' Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects
#' from restricted maximum likelihood. \emph{Biometrics}, 53(3), 983-997.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6, effects = c(-0.5, -0.5, 0, 0, 0.5, 0.5))
#' des <- design_rcbd(fld, trt, orientation = "row", seed = 1)
#' td <- simulate_trial_data(des, seed = 2)
#' fit <- fit_design_model(td)
#' ct <- estimate_contrasts(fit)
#' ct$global_test
#' @export
estimate_contrasts <- function(fit,
                               contrasts = "pairwise",
                               ref = 1L,
                               alpha = 0.05,
                               p_adjust = c("holm", "BH", "bonferroni", "none")) {
  if (!inherits(fit, "agri_fit")) {
    stop("`fit` must be an `agri_fit` object.", call. = FALSE)
  }
  p_adjust <- match.arg(p_adjust)
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must lie strictly in (0, 1).", call. = FALSE)
  }

  K <- if (is.character(contrasts) && length(contrasts) == 1L) {
    contrast_matrix(fit$treatments, type = contrasts, ref = ref)
  } else {
    contrast_matrix(fit$treatments, type = "custom", custom_matrix = contrasts)
  }
  q <- nrow(K)
  t_n <- fit$treatments$n_treatments

  if (!isTRUE(fit$converged) || any(!is.finite(fit$tau_hat)) ||
      any(!is.finite(fit$vcov_tau))) {
    empty_tab <- data.frame(
      contrast = rownames(K),
      estimate = rep(NA_real_, q),
      se = rep(NA_real_, q),
      df = rep(NA_real_, q),
      t_stat = rep(NA_real_, q),
      p_value = rep(NA_real_, q),
      p_adj = rep(NA_real_, q),
      ci_lower = rep(NA_real_, q),
      ci_upper = rep(NA_real_, q),
      stringsAsFactors = FALSE
    )
    return(structure(
      list(
        status = fit$status,
        converged = FALSE,
        table = empty_tab,
        global_test = list(f_stat = NA_real_, df1 = t_n - 1L, df2 = NA_real_,
                           p_value = NA_real_),
        K = K,
        alpha = alpha
      ),
      class = "agri_contrasts"
    ))
  }

  est <- as.numeric(K %*% fit$tau_hat)
  Sigma_k <- K %*% fit$vcov_tau %*% t(K)
  var_k <- diag(Sigma_k)
  if (any(!is.finite(var_k)) || any(var_k <= 0)) {
    return(estimate_contrasts_invalid(fit, K, alpha))
  }
  se <- sqrt(var_k)

  # Compute per-contrast Satterthwaite/KR df if kr_info present
  df_vec <- rep(as.numeric(fit$df_scalar), q)
  if (!is.null(fit$kr_info) && !is.null(fit$kr_info$kr$W_cov)) {
    kr <- fit$kr_info$kr
    idx <- fit$kr_info$idx
    Phi_trt <- kr$Phi[idx, idx, drop = FALSE]
    m_par <- nrow(kr$W_cov)
    df_max <- fit$kr_info$df_max
    for (j in seq_len(q)) {
      kj <- K[j, ]
      v_j <- as.numeric(crossprod(kj, fit$vcov_tau %*% kj))
      g_j <- numeric(m_par)
      for (i in seq_len(m_par)) {
        Mi_trt <- kr$M_list[[i]][idx, idx, drop = FALSE]
        g_j[i] <- as.numeric(crossprod(kj, Phi_trt %*% Mi_trt %*% Phi_trt %*% kj))
      }
      denom <- as.numeric(crossprod(g_j, kr$W_cov %*% g_j))
      if (is.finite(denom) && denom > 1e-16) {
        nu_j <- 2 * (v_j^2) / denom
        df_vec[j] <- min(max(1.0, nu_j), df_max)
      }
    }
  }

  t_stat <- est / se
  p_val <- 2 * stats::pt(-abs(t_stat), df = df_vec)
  p_adj <- stats::p.adjust(p_val, method = p_adjust)
  t_crit <- stats::qt(1 - alpha / 2, df = df_vec)
  ci_l <- est - t_crit * se
  ci_u <- est + t_crit * se

  tab <- data.frame(
    contrast = rownames(K),
    estimate = est,
    se = se,
    df = df_vec,
    t_stat = t_stat,
    p_value = p_val,
    p_adj = p_adj,
    ci_lower = ci_l,
    ci_upper = ci_u,
    stringsAsFactors = FALSE
  )

  # Global omnibus F-test via full-rank (t-1) Helmert contrast basis C
  C_glob <- contrast_matrix(fit$treatments, type = "helmert")
  c_est <- as.numeric(C_glob %*% fit$tau_hat)
  V_glob <- C_glob %*% fit$vcov_tau %*% t(C_glob)
  V_glob <- 0.5 * (V_glob + t(V_glob))
  df1 <- nrow(C_glob)

  L_g <- tryCatch(chol(V_glob), error = function(e) NULL)
  if (is.null(L_g)) {
    return(estimate_contrasts_invalid(fit, K, alpha))
  }
  wald_q <- sum(backsolve(L_g, c_est, transpose = TRUE)^2)

  # Kenward-Roger (1997) scaled F-test for multi-df global hypothesis (Eq. 6-8)
  f_stat <- wald_q / df1
  df2 <- as.numeric(fit$df_scalar)
  if (!is.null(fit$kr_info) && !is.null(fit$kr_info$kr$W_cov)) {
    kr <- fit$kr_info$kr
    idx <- fit$kr_info$idx
    Phi_trt <- kr$Phi[idx, idx, drop = FALSE]
    m_par <- nrow(kr$W_cov)
    # Orthogonalize C_glob wrt C * Phi_A * C^T via Cholesky
    C_Phi_A_C <- C_glob %*% fit$vcov_tau %*% t(C_glob)
    P_inv <- chol2inv(chol(0.5 * (C_Phi_A_C + t(C_Phi_A_C))))
    # Compute Theta_i = P_inv * C * Phi * M_i * Phi * C^T
    Theta_list <- vector("list", m_par)
    for (i in seq_len(m_par)) {
      Mi_trt <- kr$M_list[[i]][idx, idx, drop = FALSE]
      A_i <- C_glob %*% Phi_trt %*% Mi_trt %*% Phi_trt %*% t(C_glob)
      Theta_list[[i]] <- P_inv %*% A_i
    }
    # Kenward & Roger (1997) exact scalar invariants:
    # A1 = sum w_ij * tr(Theta_i) * tr(Theta_j); A2 = sum w_ij * tr(Theta_i * Theta_j)
    A1_kr <- 0
    A2_kr <- 0
    for (i in seq_len(m_par)) {
      tr_i <- sum(diag(Theta_list[[i]]))
      for (j in seq_len(m_par)) {
        w_ij <- kr$W_cov[i, j]
        if (w_ij == 0) next
        tr_j <- sum(diag(Theta_list[[j]]))
        tr_ij <- sum(Theta_list[[i]] * t(Theta_list[[j]]))
        A1_kr <- A1_kr + w_ij * tr_i * tr_j
        A2_kr <- A2_kr + w_ij * tr_ij
      }
    }
    B_kr <- (A1_kr + 6 * A2_kr) / (2 * df1)
    g_kr <- ((df1 + 1) * A1_kr - (df1 + 4) * A2_kr) / ((df1 + 2) * A2_kr + 1e-16)
    c1 <- g_kr / (3 * df1 + 2 * (1 - g_kr))
    c2 <- (df1 - g_kr) / (3 * df1 + 2 * (1 - g_kr))
    c3 <- (df1 + 2 - g_kr) / (3 * df1 + 2 * (1 - g_kr))
    E_star <- 1 / (1 - A2_kr / df1)
    V_star <- (2 / df1) * ((1 + c1 * B_kr) / ((1 - c2 * B_kr)^2 * (1 - c3 * B_kr)))
    rho_kr <- V_star / (2 * E_star^2)
    if (is.finite(rho_kr) && rho_kr > 0 && is.finite(E_star) && E_star > 0) {
      nu_kr <- 4 + (df1 + 2) / max(1e-8, df1 * rho_kr - 1)
      lam_kr <- nu_kr / (E_star * (nu_kr - 2))
      if (is.finite(nu_kr) && nu_kr >= 1 && is.finite(lam_kr) && lam_kr > 0) {
        df2 <- min(max(1.0, nu_kr), fit$kr_info$df_max)
        f_stat <- lam_kr * (wald_q / df1)
      }
    }
  }

  p_glob <- stats::pf(f_stat, df1 = df1, df2 = df2, lower.tail = FALSE)

  structure(
    list(
      status = fit$status,
      converged = TRUE,
      table = tab,
      global_test = list(f_stat = as.numeric(f_stat), df1 = df1,
                         df2 = as.numeric(df2), p_value = as.numeric(p_glob)),
      K = K,
      alpha = alpha
    ),
    class = "agri_contrasts"
  )
}

# Helper when contrast vcov fails PD check
estimate_contrasts_invalid <- function(fit, K, alpha) {
  q <- nrow(K)
  t_n <- fit$treatments$n_treatments
  empty_tab <- data.frame(
    contrast = rownames(K),
    estimate = rep(NA_real_, q), se = rep(NA_real_, q),
    df = rep(NA_real_, q), t_stat = rep(NA_real_, q),
    p_value = rep(NA_real_, q), p_adj = rep(NA_real_, q),
    ci_lower = rep(NA_real_, q), ci_upper = rep(NA_real_, q),
    stringsAsFactors = FALSE
  )
  structure(
    list(
      status = "invalid_vcov",
      converged = FALSE,
      table = empty_tab,
      global_test = list(f_stat = NA_real_, df1 = t_n - 1L, df2 = NA_real_,
                         p_value = NA_real_),
      K = K,
      alpha = alpha
    ),
    class = "agri_contrasts"
  )
}
