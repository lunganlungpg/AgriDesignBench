test_that("All 8 covariance structures satisfy symmetry, SPD, exact entries, and invalid-param checks", {
  fld <- create_field_grid(3, 3, row_spacing = 2, col_spacing = 1)
  specs <- list(
    list("independent", 0.0, list()),
    list("ar1_row", 0.0, list(rho_col = 0.7)),
    list("ar1_col", 0.0, list(rho_row = 0.7)),
    list("ar1xar1", 0.1, list(rho_row = 0.6, rho_col = 0.4)),
    list("exp", 0.05, list(range = 2.5)),
    list("gaus", 0.01, list(range = 2.0)),
    list("anisotropic", 0.05, list(range_major = 4.0, range_minor = 1.2, angle = pi / 6)),
    list("nonstationary", 0.05, list(range_base = 2.0, ns_grad = 0.7, hetero_strength = 0.6))
  )

  for (sp in specs) {
    cv <- build_covariance_matrix(fld, error_type = sp[[1L]], sigma2 = 2.0,
                                  nugget = sp[[2L]], params = sp[[3L]])
    expect_s3_class(cv, "agri_cov")
    expect_true(cv$validation$is_valid)
    expect_equal(cv$Sigma, t(cv$Sigma), tolerance = 1e-12)
    expect_gt(cv$validation$min_eigenvalue, 0)
    expect_equal(crossprod(cv$cholesky_upper), cv$Sigma, tolerance = 1e-11)
  }

  # Exact analytical hand check on 3x3 ar1xar1 with sigma2=2, nugget=0, rho_r=0.6, rho_c=0.4
  cv_exact <- build_covariance_matrix(fld, "ar1xar1", sigma2 = 2.0, nugget = 0.0,
                                      params = list(rho_row = 0.6, rho_col = 0.4))
  # Plot 1=(1,1), Plot 6=(2,3): dr=1, dc=2 -> 2 * 0.6^1 * 0.4^2 = 0.192
  expect_equal(cv_exact$Sigma[1L, 6L], 0.192, tolerance = 1e-12)
  # Kronecker check: Sigma == 2 * (R_row %x% R_col)
  R_r <- 0.6^abs(outer(1:3, 1:3, "-"))
  R_c <- 0.4^abs(outer(1:3, 1:3, "-"))
  expect_equal(cv_exact$Sigma, 2.0 * kronecker(R_r, R_c), tolerance = 1e-12)

  # ar1_row must give exact 0 correlation across distinct rows
  cv_row <- build_covariance_matrix(fld, "ar1_row", sigma2 = 1.0, params = list(rho_col = 0.8))
  expect_equal(cv_row$Sigma[1L, 4L], 0) # (1,1) vs (2,1)
  expect_equal(cv_row$Sigma[1L, 3L], 0.64, tolerance = 1e-12) # (1,1) vs (1,3)

  # Physical spacing check: exp distance between (1,1) and (2,1) is row_spacing=2
  cv_exp <- build_covariance_matrix(fld, "exp", sigma2 = 1.0, params = list(range = 2.0))
  expect_equal(cv_exp$Sigma[1L, 4L], exp(-1), tolerance = 1e-12)
  expect_equal(cv_exp$Sigma[1L, 2L], exp(-0.5), tolerance = 1e-12)

  # Invalid bounds & non-PD rejection
  expect_error(build_covariance_matrix(fld, "ar1xar1", params = list(rho_row = 1.0)), "\\|rho\\| < 1")
  expect_error(build_covariance_matrix(fld, "exp", params = list(range = -1)), "strictly positive")
  expect_error(validate_covariance_matrix(matrix(c(1, 2, 2, 1), 2, 2)), "not positive definite")
  expect_error(validate_covariance_matrix(matrix(c(1, 0.5, 0, 1), 2, 2)), "not symmetric")
  # Pure Gaussian with extreme range relative to spacing causes ill-conditioning / non-PD
  expect_warning(
    tryCatch(build_covariance_matrix(fld, "gaus", nugget = 0, params = list(range = 25)),
             error = function(e) warning("caught non-PD as expected")),
    ".*"
  )
})

test_that("Simulated Gaussian and non-normal spatial errors converge to target covariance Sigma", {
  fld <- create_field_grid(3, 3)
  cv <- build_covariance_matrix(fld, "ar1xar1", sigma2 = 1.5, nugget = 0.15,
                                params = list(rho_row = 0.65, rho_col = 0.45))

  for (dist in c("gaussian", "student_t", "gamma_skewed", "contaminated")) {
    E <- simulate_spatial_errors(cv, n_sim = 4000L, distribution = dist,
                                 dist_params = list(df = 6, shape = 4), seed = 55)
    expect_equal(dim(E), c(9L, 4000L))
    emp_mean <- rowMeans(E)
    emp_cov <- stats::cov(t(E))
    # Monte Carlo tolerance (~4 * SE for N=4000)
    expect_lt(max(abs(emp_mean)), 0.12)
    expect_lt(max(abs(emp_cov - cv$Sigma)), 0.15)
  }

  # Reproducibility with identical seed
  e1 <- simulate_spatial_errors(cv, n_sim = 1L, seed = 99)
  e2 <- simulate_spatial_errors(cv, n_sim = 1L, seed = 99)
  expect_identical(e1, e2)
})
