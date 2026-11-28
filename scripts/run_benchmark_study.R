# ==============================================================================
# AgriDesignBench - Milestone 7 Integrated Benchmarking Experiments
# Runs Suites A (12x12, N=144), B (6x6, N=36), and C (Robustness Stress Tests)
# with M = 1,000 Monte Carlo iterations per scenario using L'Ecuyer-CMRG streams.
# ==============================================================================

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

args <- commandArgs(trailingOnly = TRUE)
suite_arg <- if (length(args) > 0L) toupper(args[1L]) else "ALL"
run_A <- suite_arg %in% c("ALL", "A")
run_B <- suite_arg %in% c("ALL", "B")
run_C <- suite_arg %in% c("ALL", "C")

if (requireNamespace("AgriDesignBench", quietly = TRUE)) {
  library(AgriDesignBench)
} else {
  r_files <- sort(list.files("R", pattern = "\\.R$", full.names = TRUE))
  for (f in r_files) {
    if (!grepl("data\\.R$", f)) source(f, encoding = "UTF-8")
  }
}

out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_workers <- 2L
M_iter <- 1000L
cat(sprintf("Running AgriDesignBench Milestone 7 Benchmarks (M = %d, cores = %d)\n",
            M_iter, n_workers))

# ==============================================================================
# SUITE A: Equal-Resource 12x12 Grid (N = 144, t = 6, r = 24)
# ==============================================================================
fld12 <- create_field_grid(12, 12)
trtA_null <- define_treatments(6, effects = rep(0, 6))
trtA_alt <- define_treatments(6, effects = c(-0.35, -0.35, 0, 0, 0.35, 0.35))

# Precompute a rich 30-trajectory safeguarded epsilon-pool once for the 12x12 grid
if (run_A) {
cat("Precomputing safeguarded epsilon-optimal pool for 12x12 grid...\n")
opt_seed_A <- design_spatial_optimal(
  fld12, trtA_null,
  cor_model = "ar1xar1",
  cor_params = list(rho_row = 0.6, rho_col = 0.6, nugget = 0.1),
  safeguard_mode = "epsilon_pool", epsilon = 0.03,
  n_starts = 30L, max_iter = 500L, seed = 202699L
)
pool_A <- opt_seed_A$metadata$epsilon_pool
cat(sprintf("  12x12 epsilon-pool size: %d distinct spatial partitions.\n", length(pool_A$partitions)))

scenarios_A <- list(
  define_field_scenario("A1_Homog_Null", fld12, trtA_null, trend_type = "homogeneous",
                        error_type = "independent", sigma2 = 1.0),
  define_field_scenario("A2_Homog_Alt", fld12, trtA_alt, trend_type = "homogeneous",
                        error_type = "independent", sigma2 = 1.0),
  define_field_scenario("A4_Linear_Alt", fld12, trtA_alt, trend_type = "linear",
                        trend_params = list(beta_row = 2.0, beta_col = 0.5),
                        error_type = "independent", sigma2 = 1.0),
  define_field_scenario("A5_Spatial_Null", fld12, trtA_null, trend_type = "homogeneous",
                        error_type = "ar1xar1", sigma2 = 1.0, nugget = 0.20,
                        error_params = list(rho_row = 0.70, rho_col = 0.50)),
  define_field_scenario("A6_Spatial_Alt", fld12, trtA_alt, trend_type = "homogeneous",
                        error_type = "ar1xar1", sigma2 = 1.0, nugget = 0.20,
                        error_params = list(rho_row = 0.70, rho_col = 0.50))
)

strategies_A <- list(
  define_benchmark_strategy("CRD :: OLS", design_crd, model_type = "lm_crd"),
  define_benchmark_strategy("CRD :: Spatial_AR1", design_crd, model_type = "gls_ar1xar1"),
  define_benchmark_strategy("CRD :: Spline_2D", design_crd, model_type = "spline_2d"),
  define_benchmark_strategy("RCBD_Row :: OLS", design_rcbd,
                            design_args = list(orientation = "row"), model_type = "lm_rcbd"),
  define_benchmark_strategy("RCBD_Col :: OLS", design_rcbd,
                            design_args = list(orientation = "col"), model_type = "lm_rcbd"),
  define_benchmark_strategy("RCBD_Compact :: LMM", design_rcbd,
                            design_args = list(orientation = "compact"), model_type = "lmm_block"),
  define_benchmark_strategy("RepLSD_4x6x6 :: OLS", design_latin_square,
                            design_args = list(n_square_rows = 2L, n_square_cols = 2L),
                            model_type = "lm_lsd"),
  define_benchmark_strategy("RowCol_FSq :: OLS", design_row_column, model_type = "lm_rowcol"),
  define_benchmark_strategy("RowCol_FSq :: Spatial_AR1", design_row_column,
                            model_type = "gls_ar1xar1"),
  define_benchmark_strategy("SpatialOpt :: Spatial_AR1", design_spatial_optimal,
                            design_args = list(precomputed_pool = pool_A),
                            model_type = "gls_ar1xar1")
)

bench_A <- run_benchmark(
  scenarios = scenarios_A,
  strategies = strategies_A,
  n_iter = M_iter,
  n_cores = n_workers,
  master_seed = 202610L,
  baseline_strategy = "CRD :: OLS",
  verbose = TRUE
)
saveRDS(bench_A, file.path(out_dir, "suiteA_12x12_results.rds"))
utils::write.csv(bench_A$summary, file.path(out_dir, "suiteA_12x12_summary.csv"), row.names = FALSE)
cat(sprintf("Suite A finished in %.1f s.\n", bench_A$config$total_runtime_sec))
}

# ==============================================================================
# SUITE B: Native Single Latin Square 6x6 Grid (N = 36, t = 6, r = 6)
# ==============================================================================
if (run_B) {
fld6 <- create_field_grid(6, 6)
trtB_null <- define_treatments(6, effects = rep(0, 6))
trtB_alt <- define_treatments(6, effects = c(-0.70, -0.70, 0, 0, 0.70, 0.70))

opt_seed_B <- design_spatial_optimal(
  fld6, trtB_null,
  cor_model = "ar1xar1",
  cor_params = list(rho_row = 0.6, rho_col = 0.6, nugget = 0.1),
  safeguard_mode = "epsilon_pool", epsilon = 0.03,
  n_starts = 30L, max_iter = 400L, seed = 202698L
)
pool_B <- opt_seed_B$metadata$epsilon_pool

scenarios_B <- list(
  define_field_scenario("B1_Homog_Null", fld6, trtB_null, trend_type = "homogeneous",
                        error_type = "independent", sigma2 = 1.0),
  define_field_scenario("B2_Homog_Alt", fld6, trtB_alt, trend_type = "homogeneous",
                        error_type = "independent", sigma2 = 1.0),
  define_field_scenario("B3_Linear_Null", fld6, trtB_null, trend_type = "linear",
                        trend_params = list(beta_row = 2.0, beta_col = 0.5),
                        error_type = "independent", sigma2 = 1.0),
  define_field_scenario("B4_Linear_Alt", fld6, trtB_alt, trend_type = "linear",
                        trend_params = list(beta_row = 2.0, beta_col = 0.5),
                        error_type = "independent", sigma2 = 1.0),
  define_field_scenario("B5_Spatial_Null", fld6, trtB_null, trend_type = "homogeneous",
                        error_type = "ar1xar1", sigma2 = 1.0, nugget = 0.20,
                        error_params = list(rho_row = 0.70, rho_col = 0.50)),
  define_field_scenario("B6_Spatial_Alt", fld6, trtB_alt, trend_type = "homogeneous",
                        error_type = "ar1xar1", sigma2 = 1.0, nugget = 0.20,
                        error_params = list(rho_row = 0.70, rho_col = 0.50))
)

strategies_B <- list(
  define_benchmark_strategy("CRD :: OLS", design_crd, model_type = "lm_crd"),
  define_benchmark_strategy("CRD :: Spatial_AR1", design_crd, model_type = "gls_ar1xar1"),
  define_benchmark_strategy("RCBD_Row :: OLS", design_rcbd,
                            design_args = list(orientation = "row"), model_type = "lm_rcbd"),
  define_benchmark_strategy("RCBD_Compact :: OLS", design_rcbd,
                            design_args = list(orientation = "compact"), model_type = "lm_rcbd"),
  define_benchmark_strategy("LSD_Single :: OLS", design_latin_square, model_type = "lm_lsd"),
  define_benchmark_strategy("LSD_Single :: Crossed_LMM", design_latin_square, model_type = "lmm_rowcol"),
  define_benchmark_strategy("LSD_Single :: Spatial_AR1", design_latin_square, model_type = "gls_ar1xar1"),
  define_benchmark_strategy("RowCol_6x6 :: OLS", design_row_column, model_type = "lm_rowcol"),
  define_benchmark_strategy("SpatialOpt :: Spatial_AR1", design_spatial_optimal,
                            design_args = list(precomputed_pool = pool_B),
                            model_type = "gls_ar1xar1")
)

bench_B <- run_benchmark(
  scenarios = scenarios_B,
  strategies = strategies_B,
  n_iter = M_iter,
  n_cores = n_workers,
  master_seed = 202620L,
  baseline_strategy = "CRD :: OLS",
  verbose = TRUE
)
saveRDS(bench_B, file.path(out_dir, "suiteB_6x6_results.rds"))
utils::write.csv(bench_B$summary, file.path(out_dir, "suiteB_6x6_summary.csv"), row.names = FALSE)
cat(sprintf("Suite B finished in %.1f s.\n", bench_B$config$total_runtime_sec))
}

# ==============================================================================
# SUITE C: Robustness Stress Tests (Missing Plots, Non-Normal, Misspecified Cov)
# ==============================================================================
if (run_C) {
fld12 <- create_field_grid(12, 12)
trtA_alt <- define_treatments(6, effects = c(-0.35, -0.35, 0, 0, 0.35, 0.35))
scenarios_C <- list(
  define_field_scenario("C1_Miss15_MCAR", fld12, trtA_alt, trend_type = "linear",
                        trend_params = list(beta_row = 1.5, beta_col = 0.5),
                        error_type = "ar1xar1", sigma2 = 1.0, nugget = 0.20,
                        error_params = list(rho_row = 0.65, rho_col = 0.45),
                        prop_miss = 0.15, miss_mechanism = "MCAR"),
  define_field_scenario("C2_Miss15_MAR_Spatial", fld12, trtA_alt, trend_type = "linear",
                        trend_params = list(beta_row = 1.5, beta_col = 0.5),
                        error_type = "ar1xar1", sigma2 = 1.0, nugget = 0.20,
                        error_params = list(rho_row = 0.65, rho_col = 0.45),
                        prop_miss = 0.15, miss_mechanism = "MAR_spatial"),
  define_field_scenario("C3_HeavyTail_Aniso", fld12, trtA_alt, trend_type = "homogeneous",
                        error_type = "anisotropic", sigma2 = 1.0, nugget = 0.15,
                        error_params = list(range_major = 4.5, range_minor = 1.0, angle = pi / 4),
                        distribution = "student_t", dist_params = list(df = 4)),
  define_field_scenario("C4_Nonstationary_Het", fld12, trtA_alt, trend_type = "hotspot",
                        error_type = "nonstationary", sigma2 = 1.0, nugget = 0.15,
                        error_params = list(range_base = 2.5, ns_grad = 0.7, hetero_strength = 1.2))
)

strategies_C <- list(
  define_benchmark_strategy("CRD :: OLS", design_crd, model_type = "lm_crd"),
  define_benchmark_strategy("CRD :: Spline_2D", design_crd, model_type = "spline_2d"),
  define_benchmark_strategy("RCBD_Compact :: OLS", design_rcbd,
                            design_args = list(orientation = "compact"), model_type = "lm_rcbd"),
  define_benchmark_strategy("RCBD_Compact :: LMM", design_rcbd,
                            design_args = list(orientation = "compact"), model_type = "lmm_block"),
  define_benchmark_strategy("RepLSD_4x6x6 :: OLS", design_latin_square,
                            design_args = list(n_square_rows = 2L, n_square_cols = 2L),
                            model_type = "lm_lsd"),
  define_benchmark_strategy("RowCol_FSq :: OLS", design_row_column, model_type = "lm_rowcol"),
  define_benchmark_strategy("RowCol_FSq :: Spatial_AR1", design_row_column,
                            model_type = "gls_ar1xar1")
)

bench_C <- run_benchmark(
  scenarios = scenarios_C,
  strategies = strategies_C,
  n_iter = M_iter,
  n_cores = n_workers,
  master_seed = 202630L,
  baseline_strategy = "CRD :: OLS",
  verbose = TRUE
)
saveRDS(bench_C, file.path(out_dir, "suiteC_robustness_results.rds"))
utils::write.csv(bench_C$summary, file.path(out_dir, "suiteC_robustness_summary.csv"), row.names = FALSE)
cat(sprintf("Suite C finished in %.1f s.\n", bench_C$config$total_runtime_sec))
}
