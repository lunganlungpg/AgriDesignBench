test_that("Field grid geometry, spacing, serpentine ordering, and adjacency match analytic counts", {
  fld <- create_field_grid(3, 4, row_spacing = 2, col_spacing = 1.5, plot_id_order = "serpentine")
  expect_s3_class(fld, "agri_field")
  expect_equal(fld$n_plots, 12L)
  expect_true(fld$is_rectangular)
  # Serpentine row 2 must go col 4 -> 3 -> 2 -> 1
  row2 <- fld$plots[fld$plots$row == 2L, ]
  expect_equal(row2$col[order(row2$plot_id)], c(4L, 3L, 2L, 1L))
  # Physical coordinates at (row=2, col=3): x = 1.5*2 = 3.0, y = 2.5*1.5 = 3.75
  p23 <- fld$plots[fld$plots$row == 2L & fld$plots$col == 3L, ]
  expect_equal(p23$x, 3.0)
  expect_equal(p23$y, 3.75)

  # Analytic Rook edge count = 2*R*C - R - C = 24 - 3 - 4 = 17 edges (34 directed)
  W_rook <- compute_adjacency(fld, type = "rook", sparse = FALSE)
  expect_equal(sum(W_rook) / 2, 17)
  expect_equal(W_rook, t(W_rook))
  expect_equal(diag(W_rook), rep(0, 12))

  W_norm <- compute_adjacency(fld, type = "queen", row_normalized = TRUE, sparse = FALSE)
  expect_equal(rowSums(W_norm), rep(1, 12), tolerance = 1e-12)

  # Irregular masked grid
  mask <- matrix(TRUE, 3, 4)
  mask[1, 1] <- FALSE
  mask[3, 4] <- FALSE
  fld_mask <- create_field_grid(3, 4, active_mask = mask)
  expect_false(fld_mask$is_rectangular)
  expect_equal(fld_mask$n_plots, 10L)
})

test_that("Field trends center cleanly and missing-plot mechanisms obey targets", {
  fld <- create_field_grid(6, 6, row_spacing = 2, col_spacing = 1)
  for (tt in c("homogeneous", "linear", "quadratic", "sinusoidal", "hotspot", "step")) {
    val <- evaluate_field_trend(fld, trend_type = tt)
    expect_length(val, 36L)
    expect_equal(mean(val), 0, tolerance = 1e-12)
  }
  lin <- evaluate_field_trend(fld, "linear", list(beta_row = 3, beta_col = 0))
  expect_equal(max(lin) - min(lin), 6.0, tolerance = 1e-12)

  m_mcar <- simulate_missing_plots(fld, prop_miss = 0.25, mechanism = "MCAR", seed = 11)
  expect_equal(m_mcar$n_missing, 9L)
  m_mar <- simulate_missing_plots(fld, prop_miss = 0.25, mechanism = "MAR_spatial", seed = 11)
  expect_equal(m_mar$n_missing, 9L)

  y_lat <- seq_len(36)
  m_mnar <- simulate_missing_plots(fld, prop_miss = 0.25, mechanism = "MNAR_threshold",
                                   y_latent = y_lat, params = list(direction = "low"))
  expect_identical(which(m_mnar$is_missing), seq_len(9L))
})

test_that("Treatment definitions, contrast matrices, and replication validation work", {
  trt <- define_treatments(effects = c(1, 2, 3, 4), labels = c("A", "B", "C", "D"))
  expect_s3_class(trt, "agri_treatments")
  expect_equal(sum(trt$effects), 0, tolerance = 1e-12)
  expect_false(trt$is_null)

  K_pair <- contrast_matrix(trt, "pairwise")
  expect_equal(nrow(K_pair), 6L)
  expect_equal(unname(rowSums(K_pair)), rep(0, 6), tolerance = 1e-12)

  K_ctrl <- contrast_matrix(trt, "control", ref = "B")
  expect_equal(nrow(K_ctrl), 3L)
  expect_equal(unname(rowSums(K_ctrl)), rep(0, 3), tolerance = 1e-12)

  expect_error(contrast_matrix(trt, "custom", custom_matrix = matrix(1, 2, 4)), "sum to zero")
  expect_equal(validate_replication(6, 144), rep(24L, 6))
  expect_error(validate_replication(5, 144), "not divisible")
})

test_that("CRD and RCBD satisfy mathematical constraints, tiling, ANOVA match, and uniformity", {
  fld <- create_field_grid(12, 12)
  trt <- define_treatments(6)

  d_crd <- design_crd(fld, trt, seed = 101)
  expect_s3_class(d_crd, "agri_design")
  expect_equal(d_crd$replication, rep(24L, 6))
  expect_true(d_crd$connected)
  expect_equal(d_crd$efficiency$A_efficiency, 1.0, tolerance = 1e-12)

  # RCBD geometries on 12x12 for t=6
  for (ori in c("row", "col", "compact")) {
    d_rcbd <- design_rcbd(fld, trt, orientation = ori, seed = 202)
    expect_equal(d_rcbd$metadata$n_blocks, 24L)
    expect_equal(d_rcbd$efficiency$A_efficiency, 1.0, tolerance = 1e-12)
    tab <- table(d_rcbd$layout$block, d_rcbd$layout$treatment)
    expect_true(all(tab == 1L))
  }
  # Contiguous tiling failure must error cleanly (never wrap blocks across rows)
  fld_6x7 <- create_field_grid(6, 7)
  expect_error(design_rcbd(fld_6x7, trt, orientation = "row"), "cannot tile")
  d_col_6x7 <- design_rcbd(fld_6x7, trt, orientation = "col", seed = 5)
  expect_equal(d_col_6x7$metadata$n_blocks, 7L)

  # Toy RCBD manual ANOVA cross-check: 4 blocks of 3 treatments on 4x3 grid
  fld_toy <- create_field_grid(4, 3)
  d_toy <- design_rcbd(fld_toy, 3, orientation = "row", seed = 9)
  set.seed(99)
  y_toy <- 10 + 2 * as.numeric(d_toy$layout$block) + c(-1, 0, 1)[d_toy$layout$trt_idx] + rnorm(12, sd = 0.2)
  fit_lm <- lm(y_toy ~ block + treatment, data = d_toy$layout)
  fit_aov <- summary(aov(y_toy ~ block + treatment, data = d_toy$layout))[[1]]
  expect_equal(anova(fit_lm)$`F value`[2], fit_aov$`F value`[2], tolerance = 1e-10)

  # Uniformity check for RCBD block permutation (t=3, b=2, 1200 draws -> 6 perms/block)
  fld_u <- create_field_grid(2, 3)
  counts <- matrix(0L, nrow = 3L, ncol = 3L)
  set.seed(777)
  for (k in seq_len(1200L)) {
    d_u <- design_rcbd(fld_u, 3, orientation = "row")
    pos_b1 <- d_u$layout$trt_idx[d_u$layout$block_idx == 1L]
    for (col_j in 1:3) counts[col_j, pos_b1[col_j]] <- counts[col_j, pos_b1[col_j]] + 1L
  }
  p_vals <- apply(counts, 1L, function(row_c) chisq.test(row_c)$p.value)
  expect_true(all(p_vals > 0.001))
})

test_that("Latin square enforces t x t orthogonality, rejects 12x12 t=6 single, and samples both 4x4 isotopy classes", {
  fld6 <- create_field_grid(6, 6)
  trt6 <- define_treatments(6)
  d_ls6 <- design_latin_square(fld6, trt6, seed = 42)
  expect_equal(d_ls6$design_type, "latin_square")
  expect_equal(d_ls6$efficiency$A_efficiency, 1.0, tolerance = 1e-12)
  expect_true(all(table(d_ls6$layout$row_factor, d_ls6$layout$treatment) == 1L))
  expect_true(all(table(d_ls6$layout$col_factor, d_ls6$layout$treatment) == 1L))

  # Single 6x6 LSD on 12x12 grid MUST fail cleanly
  fld12 <- create_field_grid(12, 12)
  expect_error(design_latin_square(fld12, trt6), "Latin square infeasibility")

  # Replicated 2x2 grid of 6x6 Latin squares on 12x12 MUST succeed cleanly
  d_rep <- design_latin_square(fld12, trt6, n_square_rows = 2, n_square_cols = 2, seed = 42)
  expect_equal(d_rep$design_type, "replicated_latin_square")
  expect_equal(d_rep$replication, rep(24L, 6))
  expect_equal(d_rep$efficiency$A_efficiency, 1.0, tolerance = 1e-12)

  # Verify Jacobson-Matthews visits both isotopy classes of 4x4 Latin squares in exact 1:3 ratio!
  # Normalize first row and first col to 1:4 -> 4 reduced 4x4 squares:
  # Class A (size 144, cyclic group Z4): reduced square has L[2,2] == 1? No, check intercalates!
  # Count how many 2x2 intercalates each reduced 4x4 square has:
  # The cyclic square (Z4) has 4 intercalates; the Klein-4 (Z2 x Z2) has 12 intercalates!
  # Wait: in 4x4, 1 reduced square is Z2xZ2 (all 3 rows/cols swaps form 12 intercalates, 144 total),
  # and 3 reduced squares are Z4 (4 intercalates each, 432 total)!
  count_intercalates <- function(L) {
    cnt <- 0L
    for (r1 in 1:3) for (r2 in (r1 + 1L):4) {
      for (c1 in 1:3) for (c2 in (c1 + 1L):4) {
        if (L[r1, c1] == L[r2, c2] && L[r1, c2] == L[r2, c1]) cnt <- cnt + 1L
      }
    }
    cnt
  }
  set.seed(2026)
  n_draws <- 800L
  ic_counts <- integer(n_draws)
  for (i in seq_len(n_draws)) {
    L4 <- jacobson_matthews_ls(4L, burn_in = 512L)
    expect_true(all(apply(L4, 1L, function(r) identical(sort(r), 1:4))))
    expect_true(all(apply(L4, 2L, function(c) identical(sort(c), 1:4))))
    ic_counts[i] <- count_intercalates(L4)
  }
  n_z2x2 <- sum(ic_counts == 12L)
  n_z4 <- sum(ic_counts == 4L)
  expect_equal(n_z2x2 + n_z4, n_draws)
  expect_true(n_z2x2 > 0L && n_z4 > 0L)
  chi_res <- chisq.test(c(n_z2x2, n_z4), p = c(0.25, 0.75))
  expect_gt(chi_res$p.value, 0.005)
})
