# Shared working correlation wrapper delegating to build_covariance_matrix()
build_working_correlation <- function(field,
                                      cor_model = c("ar1xar1", "exp", "gaus", "independent"),
                                      cor_params = list()) {
  cor_model <- match.arg(cor_model)
  nugget <- if (!is.null(cor_params$nugget)) cor_params$nugget else 0.1
  if (cor_model == "gaus" && nugget < 1e-5) {
    stop("Gaussian spatial working correlation requires nugget >= 1e-5 to avoid near-singularity.",
         call. = FALSE)
  }
  cov_obj <- build_covariance_matrix(
    field = field,
    error_type = cor_model,
    sigma2 = 1.0,
    nugget = nugget,
    params = cor_params
  )
  cov_obj$Sigma
}

#' Generate a Spatially Optimized Treatment Allocation with Randomization Safeguards
#'
#' @description
#' Optimizes a treatment allocation on an \code{agri_field} to minimize the
#' average pairwise GLS contrast variance \eqn{\Phi_A(D; V_0)} under a working
#' spatial correlation structure \eqn{V_0}, while providing explicit
#' randomization safeguards against deterministic layout lock-in and model
#' misspecification.
#'
#' @details
#' Let \eqn{Q_w = V_0^{-1} - V_0^{-1} X_0 (X_0^T V_0^{-1} X_0)^- X_0^T V_0^{-1}}
#' denote the nuisance-projected precision matrix. For any design matrix
#' \eqn{X_\tau(D)}, the generalized treatment information matrix is
#' \eqn{C_{\mathrm{GLS}}(D) = X_\tau(D)^T Q_w X_\tau(D)}, and the A-optimality
#' criterion is
#' \deqn{\Phi_A(D; V_0) = \frac{2}{t - 1} \sum_{k=2}^t \lambda_k\!\left(C_{\mathrm{GLS}}(D)\right)^{-1}.}
#' Because a purely deterministic optimum restricts randomization support to
#' treatment-label permutations (\eqn{t!}), \code{safeguard_mode = "epsilon_pool"}
#' (default) runs multi-start simulated annealing, collects distinct spatial
#' partitions within relative tolerance \eqn{(1 + \epsilon)\Phi_A^*}, draws
#' uniformly from that near-optimal pool, applies symmetry-preserving grid flips,
#' and permutes treatment labels uniformly.
#'
#' @param field An \code{agri_field} object.
#' @param treatments An \code{agri_treatments} object or integer \eqn{t \ge 2}.
#' @param reps Optional replication vector of length \eqn{t} (defaults to equal
#'   replication).
#' @param cor_model Working spatial correlation model: \code{"ar1xar1"} (default),
#'   \code{"exp"}, \code{"gaus"}, or \code{"independent"}.
#' @param cor_params List of working correlation parameters (e.g.,
#'   \code{list(rho_row = 0.6, rho_col = 0.6, nugget = 0.1)}).
#' @param nuisance_terms Fixed nuisance model projected out during optimization:
#'   \code{"intercept"} (default), \code{"row_col"} (rows and columns fixed), or
#'   \code{"linear_trend"} (intercept + linear spatial coordinates).
#' @param safeguard_mode Randomization mode: \code{"epsilon_pool"} (default,
#'   randomization-safeguarded) or \code{"deterministic"}.
#' @param epsilon Relative optimality tolerance for \code{"epsilon_pool"}
#'   (default \code{0.02}, i.e., within 2\% of best found \eqn{\Phi_A^*}).
#' @param n_starts Number of independent simulated annealing trajectories
#'   (default \code{10L}).
#' @param max_iter Swap iterations per annealing trajectory (default \code{1500L}).
#' @param precomputed_pool Optional list returned by \code{attr(opt_design, "epsilon_pool")}
#'   or a previously computed \code{design_spatial_optimal()} object; when supplied,
#'   samples a spatial partition uniformly from the stored \eqn{\epsilon}-optimal
#'   pool (with grid symmetry flips and uniform treatment-label permutation) in
#'   \eqn{O(N)} time for fast Monte Carlo benchmarking.
#' @param seed Optional integer seed or L'Ecuyer-CMRG RNG vector.
#'
#' @return An S3 object of class \code{"agri_design"} with
#'   \code{design_type = "spatial_optimal"}.
#'
#' @references
#' Martin, R. J. (1986). On the design of experiments under spatial correlation.
#' \emph{Biometrika}, 73(2), 247-277.
#'
#' Butler, D. G., Smith, A. B., & Cullis, B. R. (2014). On the design of field
#' experiments with correlated treatment effects. \emph{Journal of Agricultural,
#' Biological, and Environmental Statistics}, 19(4), 539-555.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' d_opt <- design_spatial_optimal(fld, 6, n_starts = 4, max_iter = 400, seed = 42)
#' print(d_opt)
#' @export
design_spatial_optimal <- function(field,
                                   treatments,
                                   reps = NULL,
                                   cor_model = c("ar1xar1", "exp", "gaus", "independent"),
                                   cor_params = list(rho_row = 0.6, rho_col = 0.6, nugget = 0.1),
                                   nuisance_terms = c("intercept", "row_col", "linear_trend"),
                                   safeguard_mode = c("epsilon_pool", "deterministic"),
                                   epsilon = 0.02,
                                   n_starts = 10L,
                                   max_iter = 1500L,
                                   precomputed_pool = NULL,
                                   seed = NULL) {
  if (!inherits(field, "agri_field")) {
    stop("`field` must be an `agri_field` object.", call. = FALSE)
  }
  if (!inherits(treatments, "agri_treatments")) {
    treatments <- define_treatments(n_treatments = treatments)
  }
  cor_model <- match.arg(cor_model)
  nuisance_terms <- match.arg(nuisance_terms)
  safeguard_mode <- match.arg(safeguard_mode)

  if (!is.numeric(epsilon) || length(epsilon) != 1L || epsilon < 0) {
    stop("`epsilon` must be a non-negative numeric scalar.", call. = FALSE)
  }

  t_n <- treatments$n_treatments
  n <- field$n_plots
  reps_vec <- validate_replication(t_n, n, reps = reps)

  V0 <- build_working_correlation(field, cor_model = cor_model, cor_params = cor_params)
  R_chol <- chol(V0)
  V_inv <- chol2inv(R_chol)

  X_nuis <- switch(
    nuisance_terms,
    intercept = matrix(1, nrow = n, ncol = 1L),
    row_col = stats::model.matrix(
      ~ factor(field$plots$row) + factor(field$plots$col)
    ),
    linear_trend = cbind(1, field$plots$x_norm, field$plots$y_norm)
  )

  # Q_w = V_inv - V_inv X_0 (X_0^T V_inv X_0)^- X_0^T V_inv
  W_nuis <- R_chol %*% X_nuis
  qr_n <- qr(W_nuis)
  rk_n <- qr_n$rank
  if (rk_n == 0L) {
    Q_w <- V_inv
  } else {
    # Using whitened basis: Q_w = R_chol^T (I - Q_0 Q_0^T) R_chol?
    # Note: V_inv = R_chol_inv %*% t(R_chol_inv), whereas chol() gives upper R with V0 = R^T R!
    # Careful: V0 = t(R_chol) %*% R_chol, so V0^{-1} = R_inv %*% t(R_inv).
    # Instead compute directly via stable QR on backsolve(t(R_chol), X_nuis)!
    U_nuis <- backsolve(R_chol, X_nuis, transpose = TRUE) # R_chol^T U = X_nuis
    qr_u <- qr(U_nuis)
    rk_u <- qr_u$rank
    Q_u <- qr.Q(qr_u)[, seq_len(rk_u), drop = FALSE]
    # Project V_inv X_0 = R_chol^{-1} Q_u * ..., easier:
    # M_proj = I_n - Q_u Q_u^T; Q_w = (R_chol^{-1}) M_proj (R_chol^{-1})^T
    R_inv <- backsolve(R_chol, diag(n))
    Q_w <- R_inv %*% (diag(n) - tcrossprod(Q_u)) %*% t(R_inv)
    Q_w <- 0.5 * (Q_w + t(Q_w))
  }

  eval_phi_A <- function(assign_vec) {
    X_trt <- matrix(0, nrow = n, ncol = t_n)
    X_trt[cbind(seq_len(n), assign_vec)] <- 1
    C_gls <- crossprod(X_trt, Q_w %*% X_trt)
    C_gls <- 0.5 * (C_gls + t(C_gls))
    ev <- sort(eigen(C_gls, symmetric = TRUE, only.values = TRUE)$values)[-1L]
    if (any(ev <= 1e-8)) return(Inf)
    (2 / (t_n - 1)) * sum(1 / ev)
  }

  canonical_partition_key <- function(assign_vec) {
    # Canonical partition signature invariant to treatment label permutations
    first_occ <- match(assign_vec, unique(assign_vec))
    paste(first_occ, collapse = ",")
  }

  trt_pool <- rep(seq_len(t_n), times = reps_vec)

  if (!is.null(precomputed_pool)) {
    pool_obj <- if (inherits(precomputed_pool, "agri_design")) {
      precomputed_pool$metadata$epsilon_pool
    } else {
      precomputed_pool
    }
    if (is.null(pool_obj) || length(pool_obj$partitions) == 0L) {
      stop("Invalid `precomputed_pool` supplied to `design_spatial_optimal()`.", call. = FALSE)
    }
    opt_res <- with_reproducible_seed(seed, {
      pick <- sample.int(length(pool_obj$partitions), 1L)
      chosen_a <- pool_obj$partitions[[pick]]
      sym_perm <- sample.int(t_n)
      chosen_a <- sym_perm[chosen_a]
      list(
        trt_idx = chosen_a,
        phi_best = pool_obj$phi_best,
        phi_selected = pool_obj$phis[pick],
        n_unique_partitions = length(pool_obj$partitions),
        n_pool_trajectories = pool_obj$n_pool,
        rel_ratio = pool_obj$phis[pick] / pool_obj$phi_best,
        cand_list = pool_obj$partitions,
        cand_phis = pool_obj$phis
      )
    })
  } else {
    opt_res <- with_reproducible_seed(seed, {
      pool_assigns <- list()
      pool_phis <- numeric(0L)

      for (st in seq_len(as.integer(n_starts))) {
        cur_a <- trt_pool[sample.int(n)]
        X_trt <- matrix(0, nrow = n, ncol = t_n)
        X_trt[cbind(seq_len(n), cur_a)] <- 1
        M_mat <- Q_w %*% X_trt
        C_gls <- crossprod(X_trt, M_mat)
        C_gls <- 0.5 * (C_gls + t(C_gls))
        ev0 <- sort(eigen(C_gls, symmetric = TRUE, only.values = TRUE)$values)[-1L]
        cur_phi <- if (any(ev0 <= 1e-8)) 1e9 else (2 / (t_n - 1)) * sum(1 / ev0)

        best_a <- cur_a
        best_phi <- cur_phi
        temp <- max(0.05, 0.25 * cur_phi)
        cool <- (0.001 / temp)^(1 / max(1L, as.integer(max_iter)))

        for (it in seq_len(as.integer(max_iter))) {
          p1 <- sample.int(n, 1L)
          p2 <- sample.int(n, 1L)
          a1 <- cur_a[p1]
          a2 <- cur_a[p2]
          if (a1 == a2) next

          d1 <- Q_w[, p2] - Q_w[, p1]
          C_try <- C_gls
          col_diff <- M_mat[p2, ] - M_mat[p1, ]
          C_try[, a1] <- C_try[, a1] + col_diff
          C_try[a1, ] <- C_try[, a1]
          C_try[, a2] <- C_try[, a2] - col_diff
          C_try[a2, ] <- C_try[, a2]
          q_diag <- Q_w[p1, p1] + Q_w[p2, p2] - 2 * Q_w[p1, p2]
          m1_diff <- M_mat[p2, a1] - M_mat[p1, a1]
          m2_diff <- M_mat[p2, a2] - M_mat[p1, a2]
          C_try[a1, a1] <- C_gls[a1, a1] + 2 * m1_diff + q_diag
          C_try[a2, a2] <- C_gls[a2, a2] - 2 * m2_diff + q_diag
          C_try[a1, a2] <- C_gls[a1, a2] + m2_diff - m1_diff - q_diag
          C_try[a2, a1] <- C_try[a1, a2]

          ev_try <- sort(eigen(C_try, symmetric = TRUE, only.values = TRUE)$values)[-1L]
          if (any(ev_try <= 1e-8)) next
          new_phi <- (2 / (t_n - 1)) * sum(1 / ev_try)

          dphi <- new_phi - cur_phi
          if (dphi <= 0 || stats::runif(1L) < exp(-dphi / temp)) {
            cur_a[p1] <- a2
            cur_a[p2] <- a1
            X_trt[p1, a1] <- 0
            X_trt[p1, a2] <- 1
            X_trt[p2, a2] <- 0
            X_trt[p2, a1] <- 1
            M_mat[, a1] <- M_mat[, a1] + d1
            M_mat[, a2] <- M_mat[, a2] - d1
            C_gls <- C_try
            cur_phi <- new_phi
            if (new_phi < best_phi) {
              best_phi <- new_phi
              best_a <- cur_a
            }
          }
          temp <- temp * cool
        }

        pool_assigns[[length(pool_assigns) + 1L]] <- best_a
        pool_phis <- c(pool_phis, best_phi)
      }

      phi_star <- min(pool_phis)
      if (safeguard_mode == "deterministic") {
        chosen_a <- pool_assigns[[which.min(pool_phis)]]
        cand_list <- list(chosen_a)
        cand_phis <- phi_star
        n_unique <- 1L
        n_pool <- 1L
        pool_rel <- 1.0
      } else {
        thresh <- (1 + epsilon) * phi_star
        keep_idx <- which(pool_phis <= thresh + 1e-12)
        cand_list <- pool_assigns[keep_idx]
        cand_phis <- pool_phis[keep_idx]

        if (isTRUE(field$is_rectangular)) {
          sym_list <- list()
          sym_phis <- numeric(0L)
          R_g <- field$nrows
          C_g <- field$ncols
          for (idx_c in seq_along(cand_list)) {
            vec <- cand_list[[idx_c]]
            mat <- matrix(0L, R_g, C_g)
            mat[cbind(field$plots$row, field$plots$col)] <- vec
            flips <- list(
              mat,
              mat[rev(seq_len(R_g)), , drop = FALSE],
              mat[, rev(seq_len(C_g)), drop = FALSE],
              mat[rev(seq_len(R_g)), rev(seq_len(C_g)), drop = FALSE]
            )
            for (fm in flips) {
              sym_list[[length(sym_list) + 1L]] <- fm[cbind(field$plots$row, field$plots$col)]
              sym_phis <- c(sym_phis, cand_phis[idx_c])
            }
          }
          cand_list <- sym_list
          cand_phis <- sym_phis
        }

        keys <- vapply(cand_list, canonical_partition_key, character(1L))
        uniq_idx <- !duplicated(keys)
        cand_list <- cand_list[uniq_idx]
        cand_phis <- cand_phis[uniq_idx]
        pick <- sample.int(length(cand_list), 1L)
        chosen_a <- cand_list[[pick]]
        n_unique <- length(cand_list)
        n_pool <- length(keep_idx)
        pool_rel <- cand_phis[pick] / phi_star
      }

      sym_perm <- sample.int(t_n)
      chosen_a <- sym_perm[chosen_a]
      list(
        trt_idx = chosen_a,
        phi_best = phi_star,
        phi_selected = eval_phi_A(chosen_a),
        n_unique_partitions = n_unique,
        n_pool_trajectories = n_pool,
        rel_ratio = pool_rel,
        cand_list = cand_list,
        cand_phis = cand_phis
      )
    })
  }

  layout <- field$plots
  layout$trt_idx <- opt_res$trt_idx
  layout$treatment <- factor(treatments$labels[opt_res$trt_idx], levels = treatments$labels)

  X_trt <- stats::model.matrix(~ factor(opt_res$trt_idx, levels = seq_len(t_n)) - 1)
  C_ols <- compute_reduced_info_matrix(X_trt, X_nuis)
  eff <- design_efficiency(C_ols, reps = reps_vec)

  C_gls_final <- compute_reduced_info_matrix(X_trt, X_nuis, V_inv = V_inv)
  eff_gls <- design_efficiency(C_gls_final, reps = reps_vec)
  eff$gls_A_efficiency <- eff_gls$A_efficiency
  eff$gls_D_efficiency <- eff_gls$D_efficiency
  eff$gls_phi_A <- opt_res$phi_selected

  new_agri_design(
    design_type = "spatial_optimal",
    field = field,
    treatments = treatments,
    layout = layout,
    replication = reps_vec,
    efficiency = eff,
    metadata = list(
      seed = seed,
      cor_model = cor_model,
      cor_params = cor_params,
      nuisance_terms = nuisance_terms,
      safeguard_mode = safeguard_mode,
      epsilon = epsilon,
      phi_A_best = opt_res$phi_best,
      phi_A_selected = opt_res$phi_selected,
      n_unique_partitions = opt_res$n_unique_partitions,
      support_label_permutations = factorial(t_n),
      epsilon_pool = list(
        partitions = opt_res$cand_list,
        phis = opt_res$cand_phis,
        phi_best = opt_res$phi_best,
        n_pool = opt_res$n_pool_trajectories
      )
    )
  )
}
