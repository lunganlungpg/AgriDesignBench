#' Define a Simulation Field Scenario
#'
#' @description
#' Creates a validated simulation scenario combining field geometry, treatment
#' effects, fertility trend, spatial covariance structure, error distribution,
#' and missingness mechanism. Precomputes and caches the covariance matrix and
#' its Cholesky factor for fast Monte Carlo execution.
#'
#' @param name Unique character identifier for the scenario.
#' @param field An \code{agri_field} object.
#' @param treatments An \code{agri_treatments} object.
#' @param trend_type Fertility trend family passed to
#'   \code{\link{evaluate_field_trend}}.
#' @param trend_params List of trend parameters.
#' @param error_type Covariance structure passed to
#'   \code{\link{build_covariance_matrix}}.
#' @param sigma2 Marginal error variance (default \code{1.0}).
#' @param nugget Nugget variance fraction in \eqn{[0, 1)} (default \code{0.0}).
#' @param error_params List of spatial covariance parameters.
#' @param distribution Error distribution (\code{"gaussian"},
#'   \code{"student_t"}, \code{"gamma_skewed"}, \code{"contaminated"}).
#' @param dist_params Distribution parameter list.
#' @param mu Overall baseline mean (default \code{0.0}).
#' @param prop_miss Missing plot proportion in \eqn{[0, 0.5]} (default \code{0.0}).
#' @param miss_mechanism Missingness mechanism (\code{"MCAR"},
#'   \code{"MAR_spatial"}, or \code{"MNAR_threshold"}).
#' @param miss_params List of missingness parameters.
#'
#' @return An S3 object of class \code{"agri_scenario"}.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6)
#' sc <- define_field_scenario("spatial", fld, trt, error_type = "ar1xar1",
#'                             error_params = list(rho_row = 0.7, rho_col = 0.5), nugget = 0.2)
#' @export
define_field_scenario <- function(name,
                                  field,
                                  treatments,
                                  trend_type = "homogeneous",
                                  trend_params = list(),
                                  error_type = "independent",
                                  sigma2 = 1.0,
                                  nugget = 0.0,
                                  error_params = list(),
                                  distribution = "gaussian",
                                  dist_params = list(),
                                  mu = 0.0,
                                  prop_miss = 0.0,
                                  miss_mechanism = "MCAR",
                                  miss_params = list()) {
  if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
    stop("`name` must be a non-empty string.", call. = FALSE)
  }
  if (!inherits(field, "agri_field")) {
    stop("`field` must be an `agri_field` object.", call. = FALSE)
  }
  if (!inherits(treatments, "agri_treatments")) {
    treatments <- define_treatments(n_treatments = treatments)
  }

  cov_spec <- build_covariance_matrix(
    field = field,
    error_type = error_type,
    sigma2 = sigma2,
    nugget = nugget,
    params = error_params
  )
  trend_vec <- evaluate_field_trend(field, trend_type = trend_type,
                                    params = trend_params, center = TRUE)

  structure(
    list(
      name = name,
      field = field,
      treatments = treatments,
      trend_type = trend_type,
      trend_params = trend_params,
      trend_vec = trend_vec,
      error_type = error_type,
      sigma2 = sigma2,
      nugget = nugget,
      error_params = error_params,
      cov_spec = cov_spec,
      distribution = distribution,
      dist_params = dist_params,
      mu = mu,
      prop_miss = prop_miss,
      miss_mechanism = miss_mechanism,
      miss_params = miss_params
    ),
    class = "agri_scenario"
  )
}

#' Define a Competing (Design, Analysis Model) Benchmark Strategy
#'
#' @description
#' Pairs an experimental design generator function (with its arguments) and an
#' analysis model specification so design effects and model-fitting effects can
#' be benchmarked independently.
#'
#' @param name Unique character name for the strategy.
#' @param design_fn Design generator function (e.g., \code{\link{design_crd}},
#'   \code{\link{design_rcbd}}, \code{\link{design_latin_square}},
#'   \code{\link{design_row_column}}).
#' @param design_args Named list of extra arguments passed to \code{design_fn}
#'   (excluding \code{field}, \code{treatments}, and \code{seed}).
#' @param model_type Analysis model specification passed to
#'   \code{\link{fit_design_model}} (default \code{"auto"}).
#' @param spatial_nuisance Passed to \code{\link{fit_design_model}}.
#' @param allow_misspecified Passed to \code{\link{fit_design_model}}.
#'
#' @return An S3 object of class \code{"agri_strategy"}.
#'
#' @examples
#' st <- define_benchmark_strategy("rcbd_row_lm", design_rcbd,
#'                                 design_args = list(orientation = "row"),
#'                                 model_type = "lm_rcbd")
#' @export
define_benchmark_strategy <- function(name,
                                      design_fn,
                                      design_args = list(),
                                      model_type = "auto",
                                      spatial_nuisance = "none",
                                      allow_misspecified = FALSE) {
  if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
    stop("`name` must be a non-empty string.", call. = FALSE)
  }
  if (!is.function(design_fn)) {
    stop("`design_fn` must be a design generator function.", call. = FALSE)
  }
  structure(
    list(
      name = name,
      design_fn = design_fn,
      design_args = design_args,
      model_type = model_type,
      spatial_nuisance = spatial_nuisance,
      allow_misspecified = allow_misspecified
    ),
    class = "agri_strategy"
  )
}

# Derive deterministic independent L'Ecuyer-CMRG streams per iteration and role
derive_iteration_streams <- function(master_seed, n_iter, n_strategies) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_kind <- RNGkind()
  on.exit({
    suppressWarnings(do.call(RNGkind, as.list(old_kind)))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  RNGkind("L'Ecuyer-CMRG")
  set.seed(as.integer(master_seed))
  cur_stream <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

  field_seeds <- vector("list", n_iter)
  miss_seeds <- vector("list", n_iter)
  design_seeds <- vector("list", n_strategies)
  for (d in seq_len(n_strategies)) design_seeds[[d]] <- vector("list", n_iter)

  for (m in seq_len(n_iter)) {
    cur_stream <- parallel::nextRNGStream(cur_stream)
    field_seeds[[m]] <- cur_stream
    cur_stream <- parallel::nextRNGStream(cur_stream)
    miss_seeds[[m]] <- cur_stream
    for (d in seq_len(n_strategies)) {
      cur_stream <- parallel::nextRNGStream(cur_stream)
      design_seeds[[d]][[m]] <- cur_stream
    }
  }

  list(field = field_seeds, miss = miss_seeds, design = design_seeds)
}

# Top-level internal worker function (clean closure without capturing outer frames)
.run_one_benchmark_iter <- function(m, sc_obj, strat_list, f_seed, m_seed,
                                    d_seeds, fixed_des, K_contrast,
                                    alpha_val, padj_m) {
  err_vec <- simulate_spatial_errors(
    sc_obj$cov_spec, n_sim = 1L,
    distribution = sc_obj$distribution,
    dist_params = sc_obj$dist_params,
    seed = f_seed
  )

  pre_miss <- if (sc_obj$miss_mechanism != "MNAR_threshold") {
    simulate_missing_plots(
      sc_obj$field, prop_miss = sc_obj$prop_miss,
      mechanism = sc_obj$miss_mechanism,
      params = sc_obj$miss_params,
      seed = m_seed
    )
  } else {
    NULL
  }

  n_s <- length(strat_list)
  out_list <- vector("list", n_s)

  for (d_idx in seq_len(n_s)) {
    st <- strat_list[[d_idx]]
    des <- if (!is.null(fixed_des)) {
      fixed_des[[d_idx]]
    } else {
      args <- c(list(field = sc_obj$field, treatments = sc_obj$treatments,
                     seed = d_seeds[[d_idx]][[m]]),
                st$design_args)
      do.call(st$design_fn, args)
    }

    tau_vec <- sc_obj$treatments$effects[des$layout$trt_idx]
    y_lat <- as.numeric(sc_obj$mu + tau_vec + sc_obj$trend_vec + err_vec)

    miss_res <- if (!is.null(pre_miss)) {
      pre_miss
    } else {
      simulate_missing_plots(
        sc_obj$field, prop_miss = sc_obj$prop_miss,
        mechanism = "MNAR_threshold",
        y_latent = y_lat,
        params = sc_obj$miss_params,
        seed = m_seed
      )
    }

    df <- des$layout
    df$trend <- sc_obj$trend_vec
    df$error <- err_vec
    df$y_latent <- y_lat
    df$is_missing <- miss_res$is_missing
    df$y <- ifelse(df$is_missing, NA_real_, df$y_latent)

    td <- structure(
      list(data = df, design = des, cov_spec = sc_obj$cov_spec,
           mu = sc_obj$mu, trend_type = sc_obj$trend_type,
           missing_summary = miss_res),
      class = "agri_trial_data"
    )

    fit <- fit_design_model(
      td,
      model_type = st$model_type,
      spatial_nuisance = st$spatial_nuisance,
      allow_misspecified = st$allow_misspecified
    )
    ct <- estimate_contrasts(fit, contrasts = K_contrast,
                             alpha = alpha_val, p_adjust = padj_m)

    out_list[[d_idx]] <- list(
      status = ct$status,
      design_type = des$design_type,
      model_type = fit$model_type,
      est = ct$table$estimate,
      se = ct$table$se,
      pval = ct$table$p_value,
      padj = ct$table$p_adj,
      cil = ct$table$ci_lower,
      ciu = ct$table$ci_upper,
      p_global = ct$global_test$p_value,
      runtime_sec = fit$runtime_sec
    )
  }
  out_list
}

# Top-level worker wrapper (clean namespace environment; avoids serializing caller frames)
.worker_exec_iter <- function(m) {
  p <- get(".adb_worker_payload", envir = .GlobalEnv)
  .run_one_benchmark_iter(
    m, p$sc_obj, p$strat_list, p$f_seeds[[m]], p$m_seeds[[m]],
    p$d_seeds, p$fixed_des, p$K_contrast, p$alpha_val, p$padj_m
  )
}

#' Run a Reproducible Monte Carlo Design Benchmarking Study
#'
#' @description
#' Executes a Common Random Numbers (CRN) Monte Carlo simulation comparing
#' competing \code{agri_strategy} design-and-analysis pairs across one or more
#' \code{agri_scenario} field environments.
#'
#' @details
#' Uses independent L'Ecuyer-CMRG sub-streams assigned deterministically per
#' iteration \eqn{m \in \{1, \dots, M\}} and component (field error, missingness
#' mask, and design randomization), guaranteeing bitwise-identical results across
#' sequential (\code{n_cores = 1}) and parallel PSOCK (\code{n_cores > 1}) runs.
#'
#' By default (\code{fixed_layouts = FALSE}), a fresh randomization of each
#' design is drawn on every iteration \eqn{m} (unconditional pre-planting
#' operating characteristics), while all designs on iteration \eqn{m} experience
#' the exact same field error vector \eqn{\boldsymbol{\varepsilon}^{(m)}}.
#'
#' @param scenarios List of \code{agri_scenario} objects (or a single
#'   \code{agri_scenario}).
#' @param strategies List of \code{agri_strategy} objects (or a single
#'   \code{agri_strategy}).
#' @param n_iter Positive integer number of Monte Carlo iterations (default
#'   \code{1000L}).
#' @param alpha Significance level in \eqn{(0, 1)} (default \code{0.05}).
#' @param contrasts Contrast type passed to \code{\link{estimate_contrasts}}
#'   (default \code{"pairwise"}).
#' @param p_adjust Multiplicity adjustment method (default \code{"holm"}).
#' @param fixed_layouts Logical; if \code{FALSE} (default), re-randomizes
#'   designs on every iteration; if \code{TRUE}, holds one layout fixed per
#'   strategy to inspect conditional layout bias.
#' @param n_cores Positive integer worker count for parallel PSOCK execution
#'   (default \code{1L}).
#' @param master_seed Integer master seed for L'Ecuyer-CMRG streams (default
#'   \code{2026L}).
#' @param baseline_strategy Optional baseline strategy name for Relative
#'   Efficiency calculations.
#' @param verbose Logical; print progress updates (default \code{TRUE}).
#'
#' @return An S3 object of class \code{"agri_benchmark"} containing
#'   \code{summary} (\code{agri_bench_summary} table), \code{records} (raw
#'   iteration arrays), and simulation metadata.
#'
#' @examples
#' fld <- create_field_grid(6, 6)
#' trt <- define_treatments(6, effects = c(-0.5, -0.5, 0, 0, 0.5, 0.5))
#' sc <- define_field_scenario("linear", fld, trt, trend_type = "linear",
#'                             trend_params = list(beta_row = 2))
#' st_crd <- define_benchmark_strategy("crd", design_crd, model_type = "lm_crd")
#' st_rcbd <- define_benchmark_strategy("rcbd", design_rcbd,
#'                                      design_args = list(orientation = "row"),
#'                                      model_type = "lm_rcbd")
#' res <- run_benchmark(list(sc), list(st_crd, st_rcbd), n_iter = 25, verbose = FALSE)
#' format_benchmark_table(res)
#' @export
run_benchmark <- function(scenarios,
                          strategies,
                          n_iter = 1000L,
                          alpha = 0.05,
                          contrasts = "pairwise",
                          p_adjust = "holm",
                          fixed_layouts = FALSE,
                          n_cores = 1L,
                          master_seed = 2026L,
                          baseline_strategy = NULL,
                          verbose = TRUE) {
  if (inherits(scenarios, "agri_scenario")) scenarios <- list(scenarios)
  if (inherits(strategies, "agri_strategy")) strategies <- list(strategies)
  if (!is.list(scenarios) || length(scenarios) == 0L ||
      !all(vapply(scenarios, inherits, logical(1L), "agri_scenario"))) {
    stop("`scenarios` must be a non-empty list of `agri_scenario` objects.", call. = FALSE)
  }
  if (!is.list(strategies) || length(strategies) == 0L ||
      !all(vapply(strategies, inherits, logical(1L), "agri_strategy"))) {
    stop("`strategies` must be a non-empty list of `agri_strategy` objects.", call. = FALSE)
  }
  if (!is.numeric(n_iter) || length(n_iter) != 1L || n_iter < 1 || n_iter != floor(n_iter)) {
    stop("`n_iter` must be a positive integer.", call. = FALSE)
  }
  n_iter <- as.integer(n_iter)
  n_cores <- max(1L, as.integer(n_cores))

  t0_total <- proc.time()[3L]
  streams <- derive_iteration_streams(master_seed, n_iter, length(strategies))

  # Setup optional PSOCK cluster cleanly
  cl <- NULL
  if (n_cores > 1L) {
    cl <- parallel::makePSOCKcluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    pkg_installed <- requireNamespace("AgriDesignBench", quietly = TRUE)
    if (pkg_installed) {
      parallel::clusterEvalQ(cl, library(AgriDesignBench))
    } else {
      r_files <- normalizePath(sort(list.files("R", pattern = "\\.R$", full.names = TRUE)))
      if (length(r_files) == 0L) {
        stop("Cannot locate AgriDesignBench package or source R/ files for workers.",
             call. = FALSE)
      }
      parallel::clusterExport(cl, varlist = "r_files", envir = environment())
      parallel::clusterEvalQ(cl, {
        for (f in r_files) source(f, encoding = "UTF-8")
      })
    }
  }

  # Save and restore outer RNGkind around L'Ecuyer seed usage inside workers/local runs
  old_kind <- RNGkind()
  on.exit(suppressWarnings(do.call(RNGkind, as.list(old_kind))), add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  if (!is.null(cl)) {
    parallel::clusterEvalQ(cl, RNGkind("L'Ecuyer-CMRG"))
  }

  all_records <- list()

  for (sc in scenarios) {
    if (isTRUE(verbose)) {
      message(sprintf("[AgriDesignBench] Running scenario '%s' (%d iterations)...",
                      sc$name, n_iter))
    }
    K_mat <- contrast_matrix(sc$treatments, type = contrasts)
    theta_true <- as.numeric(K_mat %*% sc$treatments$effects)
    q <- length(theta_true)

    # Pre-generate fixed layouts if fixed_layouts = TRUE
    fixed_des_list <- if (isTRUE(fixed_layouts)) {
      lapply(seq_along(strategies), function(d_idx) {
        st <- strategies[[d_idx]]
        args <- c(list(field = sc$field, treatments = sc$treatments,
                       seed = streams$design[[d_idx]][[1L]]),
                  st$design_args)
        do.call(st$design_fn, args)
      })
    } else {
      NULL
    }

    iter_results <- if (is.null(cl)) {
      lapply(seq_len(n_iter), function(m) {
        .run_one_benchmark_iter(
          m, sc, strategies, streams$field[[m]], streams$miss[[m]],
          streams$design, fixed_des_list, K_mat, alpha, p_adjust
        )
      })
    } else {
      payload_env <- new.env(parent = emptyenv())
      payload_env$.adb_worker_payload <- list(
        sc_obj = sc, strat_list = strategies,
        f_seeds = streams$field, m_seeds = streams$miss,
        d_seeds = streams$design, fixed_des = fixed_des_list,
        K_contrast = K_mat, alpha_val = alpha, padj_m = p_adjust
      )
      parallel::clusterExport(cl, varlist = ".adb_worker_payload", envir = payload_env)
      parallel::parLapply(cl, seq_len(n_iter), .worker_exec_iter)
    }

    # Unpack per-strategy matrices cleanly
    for (d_idx in seq_along(strategies)) {
      st <- strategies[[d_idx]]
      est_mat <- matrix(NA_real_, nrow = q, ncol = n_iter)
      se_mat <- matrix(NA_real_, nrow = q, ncol = n_iter)
      pval_mat <- matrix(NA_real_, nrow = q, ncol = n_iter)
      padj_mat <- matrix(NA_real_, nrow = q, ncol = n_iter)
      cil_mat <- matrix(NA_real_, nrow = q, ncol = n_iter)
      ciu_mat <- matrix(NA_real_, nrow = q, ncol = n_iter)
      p_global <- numeric(n_iter)
      status_vec <- character(n_iter)
      rt_vec <- numeric(n_iter)

      for (m in seq_len(n_iter)) {
        res_m <- iter_results[[m]][[d_idx]]
        status_vec[m] <- res_m$status
        p_global[m] <- res_m$p_global
        rt_vec[m] <- res_m$runtime_sec
        est_mat[, m] <- res_m$est
        se_mat[, m] <- res_m$se
        pval_mat[, m] <- res_m$pval
        padj_mat[, m] <- res_m$padj
        cil_mat[, m] <- res_m$cil
        ciu_mat[, m] <- res_m$ciu
      }

      all_records[[length(all_records) + 1L]] <- list(
        scenario = sc$name,
        strategy = st$name,
        design_type = iter_results[[1L]][[d_idx]]$design_type,
        model_type = iter_results[[1L]][[d_idx]]$model_type,
        n_plots = sc$field$n_plots,
        is_null = sc$treatments$is_null,
        n_iter = n_iter,
        alpha = alpha,
        theta_true = theta_true,
        contrast_names = rownames(K_mat),
        status = status_vec,
        p_global = p_global,
        runtime_sec = rt_vec,
        est_mat = est_mat,
        se_mat = se_mat,
        pval_mat = pval_mat,
        padj_mat = padj_mat,
        cil_mat = cil_mat,
        ciu_mat = ciu_mat
      )
    }
  }

  summary_df <- summarize_simulation_metrics(all_records, baseline_strategy = baseline_strategy)
  total_elapsed <- as.numeric(proc.time()[3L] - t0_total)

  structure(
    list(
      summary = summary_df,
      records = all_records,
      config = list(
        n_iter = n_iter,
        alpha = alpha,
        contrasts = contrasts,
        p_adjust = p_adjust,
        fixed_layouts = fixed_layouts,
        n_cores = n_cores,
        master_seed = master_seed,
        total_runtime_sec = total_elapsed
      )
    ),
    class = "agri_benchmark"
  )
}

#' @rdname run_benchmark
#' @param x An \code{agri_benchmark} object.
#' @param ... Additional arguments (unused).
#' @export
print.agri_benchmark <- function(x, ...) {
  cat(sprintf("<agri_benchmark> %d (scenario x strategy) evaluations | M = %d iter | %.2fs\n",
              nrow(x$summary), x$config$n_iter, x$config$total_runtime_sec))
  print(format_benchmark_table(x))
  invisible(x)
}
