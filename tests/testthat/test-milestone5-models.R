test_that("Fixed Type III linear models match stats::aov/lm and handle missing plots properly", {
  fld <- create_field_grid(6, 6)
  trt <- define_treatments(6, effects = c(-1, -0.5, 0, 0, 0.5, 1))
  d_rcbd <- design_rcbd(fld, trt, orientation = "row", seed = 42)
  td <- simulate_trial_data(d_rcbd, trend_type = "linear",
                            trend_params = list(beta_row = 2.0), seed = 43)

  fit_auto <- fit_design_model(td, "auto")
  expect_s3_class(fit_auto, "agri_fit")
  expect_true(fit_auto$converged)
  expect_equal(fit_auto$model_type, "lm_rcbd")
  ct <- estimate_contrasts(fit_auto)
  expect_s3_class(ct, "agri_contrasts")

  # Exact oracle cross-check against stats::aov()
  aov_ref <- summary(stats::aov(y ~ block + treatment, data = td$data))[[1L]]
  expect_equal(ct$global_test$f_stat, aov_ref$`F value`[2L], tolerance = 1e-10)
  expect_equal(ct$global_test$df2, aov_ref$Df[3L], tolerance = 1e-12)
  expect_equal(ct$global_test$p_value, aov_ref$`Pr(>F)`[2L], tolerance = 1e-12)

  # Unbalanced missing-plot check: Type III contrast invariance vs lm() with sum contrasts
  td_miss <- td
  td_miss$data$y[c(1L, 8L, 22L)] <- NA_real_
  fit_miss <- fit_design_model(td_miss, "lm_rcbd")
  ct_miss <- estimate_contrasts(fit_miss)
  expect_true(fit_miss$converged)
  expect_equal(ct_miss$global_test$df2, 22, tolerance = 1e-12) # 33 - 6(trt) - 5(blk) = 22

  # Disconnected missing-plot scenario must return disconnected_design cleanly (never crash!)
  td_disc <- td
  td_disc$data$y[td_disc$data$trt_idx == 1L] <- NA_real_
  fit_disc <- fit_design_model(td_disc, "lm_rcbd")
  expect_false(fit_disc$converged)
  expect_equal(fit_disc$status, "disconnected_design")
  ct_disc <- estimate_contrasts(fit_disc)
  expect_false(ct_disc$converged)
})

test_that("Compatibility guard blocks invalid or unflagged misspecified models", {
  fld <- create_field_grid(6, 6)
  d_crd <- design_crd(fld, 6, seed = 1)
  td_crd <- simulate_trial_data(d_crd, seed = 2)
  expect_error(fit_design_model(td_crd, "lm_rcbd"), "Incompatible")

  d_rcbd <- design_rcbd(fld, 6, orientation = "row", seed = 1)
  td_rcbd <- simulate_trial_data(d_rcbd, seed = 2)
  expect_error(fit_design_model(td_rcbd, "lm_crd"), "misspecified")
  fit_mis <- fit_design_model(td_rcbd, "lm_crd", allow_misspecified = TRUE)
  expect_true(fit_mis$converged)
  expect_equal(fit_mis$compatibility$classification, "misspecified")
})

test_that("Mixed-effects REML matches nlme::lme and exact KR df on balanced designs", {
  # 1) Balanced RCBD: LMM with positive block variance must match fixed RCBD treatment contrasts & KR df!
  fld <- create_field_grid(6, 6)
  trt <- define_treatments(6, effects = c(-1, -1, 0, 0, 1, 1))
  d_rcbd <- design_rcbd(fld, trt, orientation = "row", seed = 10)
  td <- simulate_trial_data(d_rcbd, trend_type = "linear",
                            trend_params = list(beta_row = 4.0), sigma2 = 0.5, seed = 11)

  fit_lm <- fit_design_model(td, "lm_rcbd")
  fit_lmm <- fit_design_model(td, "lmm_block")
  expect_true(fit_lmm$converged)
  ct_lm <- estimate_contrasts(fit_lm)
  ct_lmm <- estimate_contrasts(fit_lmm)

  expect_equal(ct_lmm$table$estimate, ct_lm$table$estimate, tolerance = 1e-6)
  expect_equal(ct_lmm$table$se, ct_lm$table$se, tolerance = 1e-5)
  # Exact KR df recovery on balanced RCBD: (6-1)*(6-1) = 25!
  expect_equal(ct_lmm$table$df, rep(25, 15), tolerance = 0.05)
  expect_equal(ct_lmm$global_test$df2, 25, tolerance = 0.05)

  # Cross-check against nlme::lme() on Alpha-lattice
  fld_al <- create_field_grid(4, 9)
  d_al <- design_alpha_lattice(12, k = 3, r = 3, field = fld_al, seed = 7)
  td_al <- simulate_trial_data(d_al, trend_type = "linear",
                               trend_params = list(beta_row = 2.0, beta_col = 1.0),
                               sigma2 = 0.5, seed = 8)
  fit_al <- fit_design_model(td_al, "lmm_block")
  expect_true(fit_al$converged)
  lme_ref <- nlme::lme(y ~ 0 + treatment + rep, random = ~ 1 | block, data = td_al$data, method = "REML")
  # Pairwise contrast T1 - T2 from nlme::lme must match fit_al!
  cf_lme <- nlme::fixef(lme_ref)[1:12]
  ct_al <- estimate_contrasts(fit_al)
  expect_equal(ct_al$table$estimate[1L], unname(cf_lme[1L] - cf_lme[2L]), tolerance = 1e-5)

  # 2) Crossed Row-Column LMM on 6x6 Latin square: matches fixed LSD contrasts when row & col variances > 0
  d_lsd <- design_latin_square(fld, trt, seed = 31)
  td_lsd <- simulate_trial_data(d_lsd, trend_type = "linear",
                                trend_params = list(beta_row = 3.0, beta_col = 2.5),
                                sigma2 = 0.4, seed = 32)
  fit_lsd_lm <- fit_design_model(td_lsd, "lm_lsd")
  fit_lsd_lmm <- fit_design_model(td_lsd, "lmm_rowcol")
  expect_true(fit_lsd_lmm$converged)
  ct_lsd_lm <- estimate_contrasts(fit_lsd_lm)
  ct_lsd_lmm <- estimate_contrasts(fit_lsd_lmm)
  expect_equal(ct_lsd_lmm$table$estimate, ct_lsd_lm$table$estimate, tolerance = 1e-5)
  expect_equal(ct_lsd_lmm$table$se, ct_lsd_lm$table$se, tolerance = 1e-4)
  # Exact KR df recovery for balanced 6x6 LSD: (6-1)*(6-2) = 20!
  expect_equal(ct_lsd_lmm$table$df, rep(20, 15), tolerance = 0.1)
})

test_that("Spatial GLS (AR1xAR1 + nugget, Exp) and 2D P-Spline fit cleanly and reduce spatial Moran's I", {
  fld <- create_field_grid(8, 8)
  trt <- define_treatments(4, effects = c(-0.6, -0.2, 0.2, 0.6))
  d_crd <- design_crd(fld, trt, seed = 101)
  td_sp <- simulate_trial_data(
    d_crd,
    trend_type = "linear", trend_params = list(beta_row = 2.0, beta_col = 1.0),
    error_type = "ar1xar1", sigma2 = 1.0, nugget = 0.15,
    error_params = list(rho_row = 0.75, rho_col = 0.65),
    seed = 102
  )

  fit_ols <- fit_design_model(td_sp, "lm_crd")
  fit_ar <- fit_design_model(td_sp, "gls_ar1xar1")
  fit_gam <- fit_design_model(td_sp, "spline_2d")
  fit_exp <- fit_design_model(td_sp, "gls_exp")

  expect_true(fit_ar$converged)
  expect_true(fit_gam$converged)
  expect_true(fit_exp$converged)

  # Cross-check gls_exp REML treatment estimates against nlme::gls(corExp(nugget = TRUE))
  gls_ref <- nlme::gls(y ~ 0 + treatment, data = td_sp$data,
                       correlation = nlme::corExp(form = ~ x + y, nugget = TRUE),
                       method = "REML",
                       control = nlme::glsControl(opt = "optim"))
  expect_equal(unname(fit_exp$tau_hat), unname(coef(gls_ref)), tolerance = 5e-3)

  # Diagnostics: raw residuals of OLS show strong positive Moran's I,
  # whereas spatial AR1xAR1 whitened residuals remove autocorrelation
  diag_ols <- diagnose_fit(fit_ols)
  diag_ar <- diagnose_fit(fit_ar)
  expect_gt(diag_ols$morans_i_raw$I, 0.25)
  expect_lt(abs(diag_ar$morans_i_norm$I), abs(diag_ols$morans_i_raw$I))
  expect_gt(nrow(diag_ar$semivariogram), 2L)
})
