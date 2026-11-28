test_that("Visualization helpers and S3 plot methods render cleanly without device leaks", {
  tmp_pdf <- tempfile(fileext = ".pdf")
  on.exit(unlink(tmp_pdf), add = TRUE)
  dev_before <- grDevices::dev.cur()

  fld <- create_field_grid(6, 6)
  trt <- define_treatments(6, effects = c(-0.6, -0.4, -0.1, 0.1, 0.4, 0.6))
  d_crd <- design_crd(fld, trt, seed = 10)
  d_rcbd <- design_rcbd(fld, trt, orientation = "compact", seed = 11)
  d_lsd <- design_latin_square(fld, trt, seed = 12)
  d_al <- design_alpha_lattice(12, k = 3, r = 3, field = create_field_grid(4, 9), seed = 13)

  td <- simulate_trial_data(
    d_rcbd,
    trend_type = "hotspot",
    error_type = "ar1xar1",
    sigma2 = 0.8,
    nugget = 0.15,
    error_params = list(rho_row = 0.7, rho_col = 0.5),
    prop_miss = 0.12,
    miss_mechanism = "MAR_spatial",
    seed = 14
  )
  fit_sp <- fit_design_model(td, "gls_ar1xar1")

  sc <- define_field_scenario("Demo", fld, trt, trend_type = "linear",
                              trend_params = list(beta_row = 1.5))
  sts <- list(
    define_benchmark_strategy("CRD::OLS", design_crd, model_type = "lm_crd"),
    define_benchmark_strategy("RCBD::OLS", design_rcbd, model_type = "lm_rcbd")
  )
  bench <- run_benchmark(list(sc), sts, n_iter = 10L, verbose = FALSE)

  grDevices::pdf(tmp_pdf, width = 8, height = 6)
  expect_s3_class(plot(d_lsd), "agri_design")
  expect_s3_class(plot(d_al), "agri_design")
  expect_s3_class(plot(td, which = "layout"), "agri_trial_data")
  expect_s3_class(plot(td, which = "surface", layer = "trend"), "agri_trial_data")
  expect_s3_class(plot_field_surface(td, layer = "residual", model_fit = fit_sp),
                  "agri_trial_data")
  expect_s3_class(plot(td$cov_spec, type = "correlation"), "agri_cov")
  expect_s3_class(plot_covariance_heatmap(td$cov_spec, type = "variogram", field = fld),
                  "agri_cov")
  expect_s3_class(plot(bench, metric = "rmse"), "agri_benchmark")
  expect_true(is.list(plot_design_comparison_art(list(CRD = d_crd, RCBD = d_rcbd, LSD = d_lsd))))
  grDevices::dev.off()

  expect_identical(grDevices::dev.cur(), dev_before)
  expect_true(file.exists(tmp_pdf))
  expect_gt(file.info(tmp_pdf)$size, 2000)

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p1 <- to_ggplot(d_rcbd)
    p2 <- to_ggplot(td, layer = "y")
    p3 <- to_ggplot(bench, metric = "rmse")
    expect_true(inherits(p1, "gg"))
    expect_true(inherits(p2, "gg"))
    expect_true(inherits(p3, "gg"))
  } else {
    expect_error(to_ggplot(d_rcbd), "ggplot2")
  }
})
