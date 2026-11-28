# ==============================================================================
# AgriDesignBench: 5-Minute Beginner Quickstart in R
# Teaches Steps 1-6 visually with shapes, field heatmaps, tables, and graphs.
# ==============================================================================

if (requireNamespace("AgriDesignBench", quietly = TRUE)) {
  library(AgriDesignBench)
} else {
  for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) {
    if (!grepl("data\\.R$", f)) source(f, encoding = "UTF-8")
  }
}

# Step 1: Define a 6 x 6 physical field (each plot 2m x 1.5m) & 6 treatments
fld <- create_field_grid(nrows = 6, ncols = 6, row_spacing = 2.0, col_spacing = 1.5)
trt <- define_treatments(6, effects = c(-0.7, -0.4, -0.1, 0.1, 0.4, 0.7))

# Step 2: Generate three competing designs on the exact same field
d_crd  <- design_crd(fld, trt, seed = 101)
d_rcbd <- design_rcbd(fld, trt, orientation = "compact", seed = 102)
d_lsd  <- design_latin_square(fld, trt, seed = 103)

# Visual shape comparison collage:
plot_design_comparison_art(list(CRD = d_crd, RCBD_Compact = d_rcbd, Latin_Square = d_lsd))

# Step 3: Simulate realistic field fertility gradient + spatial AR(1)xAR(1) errors
td <- simulate_trial_data(
  d_rcbd,
  mu = 12.0,
  trend_type = "linear", trend_params = list(beta_row = 2.0, beta_col = 0.8),
  error_type = "ar1xar1", sigma2 = 0.9, nugget = 0.15,
  error_params = list(rho_row = 0.75, rho_col = 0.55),
  prop_miss = 0.10, miss_mechanism = "MAR_spatial",
  seed = 202
)

# Visualize plot layout with missing plots + fertility heatmap + correlation decay:
plot(td, which = "layout")
plot(td, which = "surface", layer = "y")
plot(td$cov_spec, type = "variogram", field = fld)

# Step 4 & 5: Fit statistical models & estimate pairwise contrasts
fit_ols <- fit_design_model(td, model_type = "lm_rcbd")
fit_sp  <- fit_design_model(td, model_type = "gls_ar1xar1")
print(estimate_contrasts(fit_sp)$table[1:5, ])

# Step 6: Fast mini Monte Carlo benchmark (25 iterations) & bar graph
sc <- define_field_scenario("Demo_Spatial", fld, trt, error_type = "ar1xar1",
                            sigma2 = 1.0, nugget = 0.2,
                            error_params = list(rho_row = 0.7, rho_col = 0.5))
sts <- list(
  define_benchmark_strategy("CRD :: OLS", design_crd, model_type = "lm_crd"),
  define_benchmark_strategy("RCBD :: OLS", design_rcbd,
                            design_args = list(orientation = "compact"), model_type = "lm_rcbd"),
  define_benchmark_strategy("LSD :: OLS", design_latin_square, model_type = "lm_lsd")
)
bench <- run_benchmark(list(sc), sts, n_iter = 25L, verbose = FALSE)
print(format_benchmark_table(bench))
plot(bench, metric = "rmse")
