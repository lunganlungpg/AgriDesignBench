test_that("Sequential and parallel L'Ecuyer-CMRG benchmarks produce bitwise-identical results", {
  fld <- create_field_grid(6, 6)
  trt <- define_treatments(6, effects = c(-0.5, -0.5, 0, 0, 0.5, 0.5))
  sc <- define_field_scenario("lin_grad", fld, trt, trend_type = "linear",
                              trend_params = list(beta_row = 2.0), sigma2 = 1.0)
  st_crd <- define_benchmark_strategy("crd", design_crd, model_type = "lm_crd")
  st_rcbd <- define_benchmark_strategy("rcbd", design_rcbd,
                                       design_args = list(orientation = "row"),
                                       model_type = "lm_rcbd")

  res_seq <- run_benchmark(list(sc), list(st_crd, st_rcbd), n_iter = 20L,
                           n_cores = 1L, master_seed = 999L, verbose = FALSE)
  res_par <- run_benchmark(list(sc), list(st_crd, st_rcbd), n_iter = 20L,
                           n_cores = 2L, master_seed = 999L, verbose = FALSE)

  # Bitwise identical estimates, SEs, p-values, and summaries!
  expect_identical(res_seq$records[[1L]]$est_mat, res_par$records[[1L]]$est_mat)
  expect_identical(res_seq$records[[2L]]$est_mat, res_par$records[[2L]]$est_mat)
  expect_identical(res_seq$records[[2L]]$p_global, res_par$records[[2L]]$p_global)
  # Exclude runtime columns when checking bitwise deterministic summary equality
  num_cols <- setdiff(names(res_seq$summary), c("runtime_mean", "runtime_median", "runtime_iqr"))
  expect_identical(res_seq$summary[, num_cols], res_par$summary[, num_cols])
})

test_that("Simulated CRD Type I error, analytical power, and CI coverage match exact F-distribution", {
  fld <- create_field_grid(6, 6) # N=36, t=6, r=6
  trt_null <- define_treatments(6, effects = rep(0, 6))
  trt_alt <- define_treatments(6, effects = c(-0.8, -0.8, 0, 0, 0.8, 0.8))

  sc_null <- define_field_scenario("homog_null", fld, trt_null, sigma2 = 1.0)
  sc_alt <- define_field_scenario("homog_alt", fld, trt_alt, sigma2 = 1.0)

  st_crd <- define_benchmark_strategy("crd_lm", design_crd, model_type = "lm_crd")
  st_rcbd <- define_benchmark_strategy("rcbd_lm", design_rcbd,
                                       design_args = list(orientation = "row"),
                                       model_type = "lm_rcbd")

  res <- run_benchmark(list(sc_null, sc_alt), list(st_crd, st_rcbd),
                       n_iter = 500L, n_cores = 2L, master_seed = 2026L, verbose = FALSE)
  sm <- res$summary

  # Under homogeneous null, global Type I error must bracket 0.05 within 3 MCSE, and CI coverage ~0.95
  null_crd <- sm[sm$scenario == "homog_null" & sm$strategy == "crd_lm", ]
  expect_lt(abs(null_crd$global_type1_error - 0.05), 3 * null_crd$global_rejection_mcse + 0.005)
  expect_lt(abs(null_crd$ci_coverage - 0.95), 3 * null_crd$ci_coverage_mcse + 0.005)
  expect_lt(abs(null_crd$se_ratio - 1.0), 0.1)

  # Exact analytical power via non-central F for CRD: ncp = r * sum(tau_k^2) / sigma^2
  # tau = (-0.8,-0.8,0,0,0.8,0.8), sum(tau^2) = 4 * 0.64 = 2.56, r = 6 -> ncp = 15.36
  ncp_crd <- 6 * sum(trt_alt$effects^2) / 1.0
  f_crit_crd <- stats::qf(0.95, df1 = 5, df2 = 30)
  exact_pwr_crd <- stats::pf(f_crit_crd, df1 = 5, df2 = 30, ncp = ncp_crd, lower.tail = FALSE)

  alt_crd <- sm[sm$scenario == "homog_alt" & sm$strategy == "crd_lm", ]
  expect_lt(abs(alt_crd$global_power - exact_pwr_crd), 3 * alt_crd$global_rejection_mcse + 0.005)
  # Partial-null pair check: T1-T2 and T3-T4 and T5-T6 are null pairs -> FPR ~ 0.05
  expect_lt(abs(alt_crd$pairwise_fpr - 0.05), 3 * alt_crd$pairwise_fpr_mcse + 0.01)
})

test_that("Missing plots causing disconnection are counted explicitly, never silently dropped", {
  fld <- create_field_grid(4, 3) # N=12, t=3, r=4
  trt <- define_treatments(3, effects = c(-1, 0, 1))
  # High missingness (45%) guarantees some disconnected / single-rep collapses
  sc_miss <- define_field_scenario("heavy_miss", fld, trt, prop_miss = 0.45,
                                   miss_mechanism = "MCAR")
  st_rcbd <- define_benchmark_strategy("rcbd_lm", design_rcbd,
                                       design_args = list(orientation = "row"),
                                       model_type = "lm_rcbd")
  res <- run_benchmark(list(sc_miss), list(st_rcbd), n_iter = 60L,
                       master_seed = 44L, verbose = FALSE)
  sm <- res$summary
  expect_equal(sm$n_iter, 60L)
  expect_lt(sm$convergence_rate, 1.0)
  expect_equal(sm$n_valid + sm$n_disconnected + sm$n_non_converged + sm$n_invalid_vcov, 60L)
})
