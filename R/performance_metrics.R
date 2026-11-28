#' Summarize Monte Carlo Simulation Operating Characteristics and MCSEs
#'
#' @description
#' Computes estimation, hypothesis-testing, interval-estimation, and
#' computational performance metrics with exact Monte Carlo Standard Errors
#' (MCSEs) from raw simulation records, explicitly tracking convergence and
#' connectedness failures without silent omission.
#'
#' @details
#' Follows the simulation-study reporting standards of Morris, White, & Crowther
#' (2019). For contrast-level metrics averaged across \eqn{q} correlated
#' treatment contrasts within iteration \eqn{m}, MCSEs are computed from the
#' empirical variance of per-iteration contrast averages \eqn{\bar{Z}_m} across
#' \eqn{M_{\mathrm{valid}}} converged iterations:
#' \deqn{\mathrm{MCSE}(\bar{Z}) = \sqrt{\frac{\widehat{\mathrm{Var}}_m(\bar{Z}_m)}{M_{\mathrm{valid}}}}.}
#' Relative efficiency compares mean MSE (and empirical contrast variance)
#' against a reference \code{baseline_strategy} within each scenario, scaled by
#' experimental plot-budget ratio \eqn{N_0 / N} whenever designs differ in
#' total sample size.
#'
#' @param records List of per-(scenario, strategy) simulation records produced by
#'   \code{\link{run_benchmark}}.
#' @param baseline_strategy Optional character name of the reference strategy
#'   for Relative Efficiency computation (defaults to the first strategy in each
#'   scenario).
#'
#' @return A data frame of class \code{"agri_bench_summary"} containing one row
#'   per \code{(scenario, strategy)} pair with operating characteristics and
#'   MCSEs.
#'
#' @references
#' Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#' studies to evaluate statistical methods. \emph{Statistics in Medicine},
#' 38(11), 2074-2102.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6, effects = rep(0, 6))
#' sc <- define_field_scenario("homog", fld, trt)
#' st <- define_benchmark_strategy("crd_lm", design_crd, model_type = "lm_crd")
#' res <- run_benchmark(list(sc), list(st), n_iter = 20, verbose = FALSE)
#' res$summary[, c("scenario", "strategy", "convergence_rate", "global_rejection_rate")]
#' @export
summarize_simulation_metrics <- function(records, baseline_strategy = NULL) {
  if (!is.list(records) || length(records) == 0L) {
    stop("`records` must be a non-empty list of simulation record entries.", call. = FALSE)
  }

  rows <- lapply(records, function(rec) {
    M <- rec$n_iter
    statuses <- rec$status
    est_mask <- statuses != "disconnected_design"
    valid_mask <- statuses %in% c("converged_valid", "boundary_singular")
    M_est <- sum(est_mask)
    M_val <- sum(valid_mask)

    n_disc <- sum(statuses == "disconnected_design")
    n_nonc <- sum(statuses == "non_converged")
    n_ivcv <- sum(statuses == "invalid_vcov")
    n_bnd <- sum(statuses == "boundary_singular")

    est_rate <- M_est / M
    conv_rate <- M_val / M
    conv_mcse <- sqrt(conv_rate * (1 - conv_rate) / M)
    bnd_rate <- n_bnd / M

    rt_all <- rec$runtime_sec
    rt_mean <- mean(rt_all, na.rm = TRUE)
    rt_med <- stats::median(rt_all, na.rm = TRUE)
    rt_iqr <- stats::IQR(rt_all, na.rm = TRUE)

    if (M_val < 2L) {
      return(data.frame(
        scenario = rec$scenario,
        strategy = rec$strategy,
        design_type = rec$design_type,
        model_type = rec$model_type,
        n_plots = rec$n_plots,
        is_null = rec$is_null,
        n_iter = M,
        n_estimable = M_est,
        n_valid = M_val,
        estimable_rate = est_rate,
        convergence_rate = conv_rate,
        convergence_mcse = conv_mcse,
        boundary_rate = bnd_rate,
        n_disconnected = n_disc,
        n_non_converged = n_nonc,
        n_invalid_vcov = n_ivcv,
        mean_bias = NA_real_, mean_abs_bias = NA_real_, max_abs_bias = NA_real_,
        mae = NA_real_, mae_mcse = NA_real_,
        rmse = NA_real_, rmse_mcse = NA_real_,
        emp_se = NA_real_, emp_se_mcse = NA_real_,
        mod_se = NA_real_, se_ratio = NA_real_,
        mean_var_emp = NA_real_, mean_var_mod = NA_real_,
        global_rejection_rate = NA_real_, global_rejection_mcse = NA_real_,
        global_type1_error = NA_real_, global_power = NA_real_, global_fnr = NA_real_,
        pairwise_fpr = NA_real_, pairwise_fpr_mcse = NA_real_,
        pairwise_fwer = NA_real_, pairwise_fwer_adj = NA_real_,
        pairwise_power = NA_real_, pairwise_fnr = NA_real_, pairwise_fnr_mcse = NA_real_,
        ci_coverage = NA_real_, ci_coverage_mcse = NA_real_,
        ci_width = NA_real_, ci_width_mcse = NA_real_,
        runtime_mean = rt_mean, runtime_median = rt_med, runtime_iqr = rt_iqr,
        stringsAsFactors = FALSE
      ))
    }

    theta_true <- rec$theta_true
    q <- length(theta_true)
    est_mat <- rec$est_mat[, valid_mask, drop = FALSE]     # q x M_val
    se_mat <- rec$se_mat[, valid_mask, drop = FALSE]       # q x M_val
    pval_mat <- rec$pval_mat[, valid_mask, drop = FALSE]   # q x M_val
    padj_mat <- rec$padj_mat[, valid_mask, drop = FALSE]   # q x M_val
    cil_mat <- rec$cil_mat[, valid_mask, drop = FALSE]     # q x M_val
    ciu_mat <- rec$ciu_mat[, valid_mask, drop = FALSE]     # q x M_val
    pglob <- rec$p_global[valid_mask]
    alpha <- rec$alpha

    err_mat <- est_mat - theta_true # q x M_val (recycling columnwise)
    bias_j <- rowMeans(err_mat)
    mean_bias <- mean(bias_j)
    mean_abs_bias <- mean(abs(bias_j))
    max_abs_bias <- max(abs(bias_j))

    ae_m <- colMeans(abs(err_mat))
    mae <- mean(ae_m)
    mae_mcse <- stats::sd(ae_m) / sqrt(M_val)

    sq_err_m <- colMeans(err_mat^2)
    mse_mean <- mean(sq_err_m)
    rmse <- sqrt(mse_mean)
    mse_mcse <- stats::sd(sq_err_m) / sqrt(M_val)
    rmse_mcse <- if (rmse > 0) mse_mcse / (2 * rmse) else 0

    emp_var_j <- apply(est_mat, 1L, stats::var)
    emp_se_j <- sqrt(emp_var_j)
    emp_se <- sqrt(mean(emp_var_j))
    emp_se_mcse <- emp_se / sqrt(2 * (M_val - 1))

    mod_var_j <- rowMeans(se_mat^2)
    mod_se <- sqrt(mean(mod_var_j))
    se_ratio <- if (emp_se > 0) mod_se / emp_se else NA_real_

    # Global hypothesis testing
    glob_rej_ind <- as.numeric(pglob < alpha)
    glob_rej <- mean(glob_rej_ind)
    glob_mcse <- sqrt(glob_rej * (1 - glob_rej) / M_val)

    glob_t1 <- if (isTRUE(rec$is_null)) glob_rej else NA_real_
    glob_pwr <- if (!isTRUE(rec$is_null)) glob_rej else NA_real_
    glob_fnr <- if (!isTRUE(rec$is_null)) 1 - glob_rej else NA_real_

    # Pairwise null vs non-null contrasts
    null_pairs <- which(abs(theta_true) < 1e-12)
    alt_pairs <- which(abs(theta_true) >= 1e-12)

    if (length(null_pairs) > 0L) {
      rej_null <- (pval_mat[null_pairs, , drop = FALSE] < alpha)
      fpr_m <- colMeans(rej_null)
      pair_fpr <- mean(fpr_m)
      pair_fpr_mcse <- stats::sd(fpr_m) / sqrt(M_val)
      pair_fwer <- mean(apply(rej_null, 2L, any))
      rej_null_adj <- (padj_mat[null_pairs, , drop = FALSE] < alpha)
      pair_fwer_adj <- mean(apply(rej_null_adj, 2L, any))
    } else {
      pair_fpr <- NA_real_
      pair_fpr_mcse <- NA_real_
      pair_fwer <- NA_real_
      pair_fwer_adj <- NA_real_
    }

    if (length(alt_pairs) > 0L) {
      rej_alt <- (pval_mat[alt_pairs, , drop = FALSE] < alpha)
      pwr_m <- colMeans(rej_alt)
      pair_pwr <- mean(pwr_m)
      pair_fnr <- 1 - pair_pwr
      pair_fnr_mcse <- stats::sd(pwr_m) / sqrt(M_val)
    } else {
      pair_pwr <- NA_real_
      pair_fnr <- NA_real_
      pair_fnr_mcse <- NA_real_
    }

    # Confidence intervals (clustered across q contrasts per iteration)
    cov_mat <- (cil_mat <= theta_true) & (ciu_mat >= theta_true)
    cov_m <- colMeans(cov_mat)
    ci_cov <- mean(cov_m)
    ci_cov_mcse <- stats::sd(cov_m) / sqrt(M_val)

    wid_m <- colMeans(ciu_mat - cil_mat)
    ci_wid <- mean(wid_m)
    ci_wid_mcse <- stats::sd(wid_m) / sqrt(M_val)

    data.frame(
      scenario = rec$scenario,
      strategy = rec$strategy,
      design_type = rec$design_type,
      model_type = rec$model_type,
      n_plots = rec$n_plots,
      is_null = rec$is_null,
      n_iter = M,
      n_estimable = M_est,
      n_valid = M_val,
      estimable_rate = est_rate,
      convergence_rate = conv_rate,
      convergence_mcse = conv_mcse,
      boundary_rate = bnd_rate,
      n_disconnected = n_disc,
      n_non_converged = n_nonc,
      n_invalid_vcov = n_ivcv,
      mean_bias = mean_bias,
      mean_abs_bias = mean_abs_bias,
      max_abs_bias = max_abs_bias,
      mae = mae,
      mae_mcse = mae_mcse,
      rmse = rmse,
      rmse_mcse = rmse_mcse,
      emp_se = emp_se,
      emp_se_mcse = emp_se_mcse,
      mod_se = mod_se,
      se_ratio = se_ratio,
      mean_var_emp = mean(emp_var_j),
      mean_var_mod = mean(mod_var_j),
      global_rejection_rate = glob_rej,
      global_rejection_mcse = glob_mcse,
      global_type1_error = glob_t1,
      global_power = glob_pwr,
      global_fnr = glob_fnr,
      pairwise_fpr = pair_fpr,
      pairwise_fpr_mcse = pair_fpr_mcse,
      pairwise_fwer = pair_fwer,
      pairwise_fwer_adj = pair_fwer_adj,
      pairwise_power = pair_pwr,
      pairwise_fnr = pair_fnr,
      pairwise_fnr_mcse = pair_fnr_mcse,
      ci_coverage = ci_cov,
      ci_coverage_mcse = ci_cov_mcse,
      ci_width = ci_wid,
      ci_width_mcse = ci_wid_mcse,
      runtime_mean = rt_mean,
      runtime_median = rt_med,
      runtime_iqr = rt_iqr,
      stringsAsFactors = FALSE
    )
  })

  df <- do.call(rbind, rows)
  rownames(df) <- NULL

  # Compute Relative Efficiency (and paired CRN MCSE!) against baseline per scenario
  df <- add_relative_efficiency(df, records, baseline_strategy = baseline_strategy)
  class(df) <- c("agri_bench_summary", "data.frame")
  df
}

# Internal helper computing MSE- and variance-based Relative Efficiency per scenario
add_relative_efficiency <- function(df, records, baseline_strategy = NULL) {
  df$relative_efficiency_mse <- NA_real_
  df$relative_efficiency_mcse <- NA_real_
  df$relative_efficiency_var <- NA_real_

  rec_map <- list()
  for (rec in records) {
    rec_map[[paste0(rec$scenario, "||", rec$strategy)]] <- rec
  }

  for (sc in unique(df$scenario)) {
    idx <- which(df$scenario == sc)
    base_name <- if (!is.null(baseline_strategy) && baseline_strategy %in% df$strategy[idx]) {
      baseline_strategy
    } else {
      df$strategy[idx[1L]]
    }
    b_row <- idx[df$strategy[idx] == base_name][1L]
    mse_b <- df$rmse[b_row]^2
    var_b <- df$mean_var_emp[b_row]
    n_b <- df$n_plots[b_row]
    rec_b <- rec_map[[paste0(sc, "||", base_name)]]

    for (r_i in idx) {
      mse_t <- df$rmse[r_i]^2
      var_t <- df$mean_var_emp[r_i]
      n_t <- df$n_plots[r_i]
      if (is.finite(mse_b) && is.finite(mse_t) && mse_t > 0) {
        re_val <- (mse_b / mse_t) * (n_b / n_t)
        df$relative_efficiency_mse[r_i] <- re_val
        df$relative_efficiency_var[r_i] <- (var_b / var_t) * (n_b / n_t)

        # Paired delta-method MCSE over jointly valid iterations
        rec_t <- rec_map[[paste0(sc, "||", df$strategy[r_i])]]
        if (!is.null(rec_b) && !is.null(rec_t)) {
          ok_b <- rec_b$status %in% c("converged_valid", "boundary_singular")
          ok_t <- rec_t$status %in% c("converged_valid", "boundary_singular")
          both <- ok_b & ok_t
          if (sum(both) >= 3L && r_i != b_row) {
            err_b <- colMeans((rec_b$est_mat[, both, drop = FALSE] - rec_b$theta_true)^2)
            err_t <- colMeans((rec_t$est_mat[, both, drop = FALSE] - rec_t$theta_true)^2)
            mb <- mean(err_b); mt <- mean(err_t)
            if (mt > 0) {
              # Var(mb/mt) approx (1/mt^2)*Var(mb)/m + (mb^2/mt^4)*Var(mt)/m - 2*(mb/mt^3)*Cov(mb,mt)/m
              m_j <- sum(both)
              cv <- stats::cov(cbind(err_b, err_t)) / m_j
              g <- c(1 / mt, -mb / (mt^2)) * (n_b / n_t)
              var_re <- as.numeric(crossprod(g, cv %*% g))
              df$relative_efficiency_mcse[r_i] <- sqrt(max(0, var_re))
            }
          } else if (r_i == b_row) {
            df$relative_efficiency_mcse[r_i] <- 0
          }
        }
      }
    }
  }
  df
}

#' Format a Publication-Ready Benchmark Summary Table
#'
#' @description
#' Formats an \code{agri_bench_summary} data frame into concise
#' \code{estimate (MCSE)} text columns for reporting.
#'
#' @param bench_summary An \code{agri_bench_summary} data frame (or
#'   \code{agri_benchmark} object).
#' @param digits Integer decimal precision (default \code{3L}).
#'
#' @return A formatted data frame.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6)
#' sc <- define_field_scenario("homog", fld, trt)
#' st <- define_benchmark_strategy("crd_lm", design_crd, model_type = "lm_crd")
#' res <- run_benchmark(list(sc), list(st), n_iter = 10, verbose = FALSE)
#' format_benchmark_table(res)
#' @export
format_benchmark_table <- function(bench_summary, digits = 3L) {
  df <- if (inherits(bench_summary, "agri_benchmark")) bench_summary$summary else bench_summary
  fmt_pair <- function(val, mcse) {
    ifelse(is.na(val), "-", sprintf(paste0("%.", digits, "f (%.", digits, "f)"), val, mcse))
  }
  data.frame(
    Scenario = df$scenario,
    Strategy = df$strategy,
    Conv = sprintf("%.1f%%", 100 * df$convergence_rate),
    MAB = sprintf(paste0("%.", digits, "f"), df$mean_abs_bias),
    RMSE = fmt_pair(df$rmse, df$rmse_mcse),
    RE_MSE = fmt_pair(df$relative_efficiency_mse, df$relative_efficiency_mcse),
    Mod_Emp_SE = sprintf("%.3f", df$se_ratio),
    Global_Rej = fmt_pair(df$global_rejection_rate, df$global_rejection_mcse),
    CI_Cov = fmt_pair(df$ci_coverage, df$ci_coverage_mcse),
    CI_Width = fmt_pair(df$ci_width, df$ci_width_mcse),
    Time_ms = sprintf("%.1f", 1000 * df$runtime_median),
    stringsAsFactors = FALSE
  )
}
