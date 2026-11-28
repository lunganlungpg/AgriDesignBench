test_that("Row-Column designs handle F-squares, incomplete RCDs, and infeasibility checks", {
  # 12x12 with t=6 -> exact balanced F-square F(12; 2^6)
  fld12 <- create_field_grid(12, 12)
  d_fsq <- design_row_column(fld12, 6, seed = 101)
  expect_s3_class(d_fsq, "agri_design")
  expect_equal(d_fsq$design_type, "row_column")
  expect_true(d_fsq$metadata$is_f_square)
  expect_true(d_fsq$connected)
  expect_equal(d_fsq$efficiency$A_efficiency, 1.0, tolerance = 1e-12)
  expect_true(all(table(d_fsq$layout$row_factor, d_fsq$layout$treatment) == 2L))
  expect_true(all(table(d_fsq$layout$col_factor, d_fsq$layout$treatment) == 2L))

  # Incomplete Youden-like row-column: 4x6 grid with t=6 (cannot be F-square since 4 < 6)
  fld4x6 <- create_field_grid(4, 6)
  d_youden <- design_row_column(fld4x6, 6, seed = 202)
  expect_false(d_youden$metadata$is_f_square)
  expect_true(d_youden$connected)
  expect_gt(d_youden$efficiency$A_efficiency, 0.85)
  expect_true(all(table(d_youden$layout$row_factor, d_youden$layout$treatment) == 1L))

  # Verify manual Type III LM matches C_trt contrast variance on 4x6 RCD
  X_trt <- model.matrix(~ factor(trt_idx, levels = 1:6) - 1, data = d_youden$layout)
  X_nuis <- model.matrix(~ row_factor + col_factor, data = d_youden$layout)
  C_check <- compute_reduced_info_matrix(X_trt, X_nuis)
  expect_equal(unname(C_check), unname(d_youden$efficiency$C_trt), tolerance = 1e-10)

  # Infeasible dimensions must error cleanly
  expect_error(design_row_column(create_field_grid(1, 6), 3), "nrows >= 2")
  # 3x3 with t=6: (3-1)*(3-1) - (6-1) = 4 - 5 = -1 <= 0 residual df
  expect_error(design_row_column(create_field_grid(3, 3), 6), "residual df")
})

test_that("BIBD verifies incidence identity, analytical efficiency, and impossible parameters", {
  # Fano plane (7, 7, 3, 3, 1)
  d7 <- design_bibd(treatments = 7, k = 3, b = 7, seed = 11)
  expect_s3_class(d7, "agri_design")
  expect_equal(d7$replication, rep(3L, 7))
  expect_equal(d7$efficiency$A_efficiency, (7 * 2) / (3 * 6), tolerance = 1e-12)
  N_inc7 <- unclass(table(d7$layout$treatment, d7$layout$block))
  expect_equal(unname(tcrossprod(N_inc7)), 2 * diag(7) + matrix(1, 7, 7), tolerance = 1e-12)

  # Complement symmetric BIBD (7, 7, 4, 4, 2)
  d7c <- design_bibd(treatments = 7, k = 4, b = 7, seed = 12)
  expect_equal(d7c$efficiency$A_efficiency, (7 * 3) / (4 * 6), tolerance = 1e-12)

  # Non-cyclic small BIBD (6, 10, 5, 3, 2)
  d6 <- design_bibd(treatments = 6, k = 3, lambda = 2, seed = 13)
  expect_equal(d6$metadata$b, 10L)
  expect_equal(d6$efficiency$A_efficiency, (6 * 2) / (3 * 5), tolerance = 1e-12)
  N_inc6 <- unclass(table(d6$layout$treatment, d6$layout$block))
  expect_equal(unname(tcrossprod(N_inc6)), 3 * diag(6) + matrix(2, 6, 6), tolerance = 1e-12)

  # Infeasible BIBDs:
  # 1) Non-integer lambda / divisibility failure: v=6, k=4, b=10 -> 10*4=40 not div by 6
  expect_error(design_bibd(6, k = 4, b = 10), "not divisible")
  # 2) Fisher's inequality: v=7, k=3, b=4? (Also fails divisibility; try v=6, k=3, b=4 -> 12/6=2=r, 2*2=4 not div by 5)
  # Wait: v=8, k=4, b=6 -> r=3, lambda*(7)=3*3=9 no; v=9, k=6, b=6 -> r=4, lambda*8=4*5=20 no;
  # Try explicit v=10, k=4, lambda=2 -> r = 2*9/3=6, b = 60/4=15 (ok). Try v=6, k=4, lambda=3 -> r=5, 6*5=30 not div by 4!
  expect_error(design_bibd(6, k = 4, lambda = 3), "not divisible")
  # 3) Bruck-Ryser-Chowla rejections:
  # Even v=22, k=7, lambda=2 (b=22, r=7): 22*7=154, 2*21=7*6=42, k-lambda=5 not square!
  expect_error(design_bibd(22, k = 7, b = 22), "Bruck-Ryser-Chowla")
  # Odd v=43, k=7, lambda=1 (projective plane of order 6): fails BRC!
  expect_error(design_bibd(43, k = 7, b = 43), "Bruck-Ryser-Chowla")
})

test_that("Alpha-lattice enforces factorability, resolvability, concurrence, and spatial contiguity", {
  # v=12, k=3, s=4, r=3 on 6x6 grid (rep = 3x4 or 6x2? Let's test 9x4: rep=3x4, blk=1x3? Wait: 3*12=36 plots!)
  # On 6x6: rep=3x4=12 (fits 2x? No, 6/3=2, 6/4!=int!). On 6x6, rep=6x2=12 (1x3 won't fit 2 cols, 3x1 fits!).
  # On 9x4: rep=3x4=12, blk=1x3? 4 not div by 3. Wait: 4x9? rep=4x3=12, blk=1x3!
  fld4x9 <- create_field_grid(4, 9)
  d_al <- design_alpha_lattice(treatments = 12, k = 3, r = 3, field = fld4x9, seed = 21)
  expect_s3_class(d_al, "agri_design")
  expect_equal(d_al$design_type, "alpha_lattice")
  expect_true(d_al$connected)
  expect_equal(d_al$metadata$alpha_class, "alpha(0,1)")
  # Every replicate must contain 1:12 exactly once
  for (rp in levels(d_al$layout$rep)) {
    expect_identical(sort(d_al$layout$trt_idx[d_al$layout$rep == rp]), 1:12)
  }
  # Every block must be contiguous spatially (max row diff <= br-1, max col diff <= bc-1)
  for (bk in levels(d_al$layout$block)) {
    sub <- d_al$layout[d_al$layout$block == bk, ]
    expect_equal(nrow(sub), 3L)
    expect_lte(max(sub$row) - min(sub$row), d_al$metadata$block_rows - 1L)
    expect_lte(max(sub$col) - min(sub$col), d_al$metadata$block_cols - 1L)
  }

  # Prime v=7 must fail for equal-block alpha-lattice
  expect_error(design_alpha_lattice(7, k = 3, r = 3), "not divisible")
})

test_that("Spatially optimized design improves GLS A-optimality and maintains randomization pool", {
  fld <- create_field_grid(6, 6)
  trt <- define_treatments(6)

  d_crd <- design_crd(fld, trt, seed = 100)
  d_opt <- design_spatial_optimal(
    fld, trt,
    cor_model = "ar1xar1",
    cor_params = list(rho_row = 0.7, rho_col = 0.7, nugget = 0.1),
    safeguard_mode = "epsilon_pool",
    epsilon = 0.03,
    n_starts = 8L,
    max_iter = 600L,
    seed = 100
  )
  expect_s3_class(d_opt, "agri_design")
  expect_true(d_opt$connected)
  expect_equal(d_opt$replication, rep(6L, 6))
  expect_gt(d_opt$metadata$n_unique_partitions, 1L)
  expect_lte(d_opt$metadata$phi_A_selected, d_opt$metadata$phi_A_best * 1.03 + 1e-10)

  # Cross-check incremental phi_A against exact matrix inverse calculation
  bwc <- if (exists("build_working_correlation", mode = "function")) {
    build_working_correlation
  } else {
    AgriDesignBench:::build_working_correlation
  }
  V0 <- bwc(fld, "ar1xar1", list(rho_row = 0.7, rho_col = 0.7, nugget = 0.1))
  V_inv <- chol2inv(chol(V0))
  X_trt_opt <- model.matrix(~ factor(trt_idx, levels = 1:6) - 1, data = d_opt$layout)
  X_nuis <- matrix(1, nrow = 36, ncol = 1L)
  C_exact <- compute_reduced_info_matrix(X_trt_opt, X_nuis, V_inv = V_inv)
  eff_exact <- design_efficiency(C_exact, rep(6, 6))
  expect_equal(d_opt$efficiency$gls_phi_A, eff_exact$mean_pairwise_var_factor, tolerance = 1e-10)

  # GLS Phi_A of spatially optimized layout must outperform random CRD under the same AR1xAR1 model
  X_trt_crd <- model.matrix(~ factor(trt_idx, levels = 1:6) - 1, data = d_crd$layout)
  C_crd_gls <- compute_reduced_info_matrix(X_trt_crd, X_nuis, V_inv = V_inv)
  phi_crd <- design_efficiency(C_crd_gls, rep(6, 6))$mean_pairwise_var_factor
  expect_lt(d_opt$efficiency$gls_phi_A, phi_crd)
})
