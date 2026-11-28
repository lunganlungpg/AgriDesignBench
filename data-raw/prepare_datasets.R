# Reproducible script to generate curated example agricultural trial datasets
# All datasets are calibrated synthetic trials with documented ground-truth DGP
# parameters stored in attributes for validation and vignette examples.

r_files <- sort(list.files("R", pattern = "\\.R$", full.names = TRUE))
for (f in r_files) {
  if (!grepl("data\\.R$", f)) source(f, encoding = "UTF-8")
}

dir.create("data", showWarnings = FALSE, recursive = TRUE)

# 1. Wheat 12x12 Uniformity & Treatment Trial (t/ha)
fld12 <- create_field_grid(12, 12, row_spacing = 2.0, col_spacing = 1.5, plot_id_order = "serpentine")
trt_wheat <- define_treatments(
  n_treatments = 6,
  effects = c(-0.45, -0.25, -0.05, 0.10, 0.25, 0.40),
  labels = c("N0", "N40", "N80", "N120", "N160", "N200")
)
des_wheat <- design_row_column(fld12, trt_wheat, seed = 202601L)
td_wheat <- simulate_trial_data(
  des_wheat,
  mu = 5.20,
  trend_type = "linear",
  trend_params = list(beta_row = 0.65, beta_col = 0.20),
  error_type = "ar1xar1",
  sigma2 = 0.16,
  nugget = 0.20,
  error_params = list(rho_row = 0.70, rho_col = 0.50),
  seed = 202602L
)
wheat_rowcol_trial <- td_wheat$data
wheat_rowcol_trial$yield_tha <- round(wheat_rowcol_trial$y, 4)
attr(wheat_rowcol_trial, "dgp_truth") <- list(
  mu = 5.20,
  effects = trt_wheat$effects,
  trend = "linear(beta_row=0.65, beta_col=0.20)",
  covariance = "ar1xar1(sigma2=0.16, nugget=0.20, rho_row=0.70, rho_col=0.50)"
)
save(wheat_rowcol_trial, file = "data/wheat_rowcol_trial.rda", compress = "bzip2")

# 2. Maize 12-Hybrid Alpha-Lattice Trial (3x12 grid, v=12, k=3, r=3)
fld_maize <- create_field_grid(3, 12, row_spacing = 3.0, col_spacing = 1.5)
trt_maize <- define_treatments(
  n_treatments = 12,
  effects = seq(-0.6, 0.6, length.out = 12),
  labels = paste0("H", sprintf("%02d", 1:12))
)
des_maize <- design_alpha_lattice(trt_maize, k = 3, r = 3, field = fld_maize, seed = 202603L)
td_maize <- simulate_trial_data(
  des_maize,
  mu = 7.40,
  trend_type = "hotspot",
  trend_params = list(centers = matrix(c(4.5, 9.0), ncol = 2L), weights = 0.85, scales = 3.5),
  error_type = "exp",
  sigma2 = 0.25,
  nugget = 0.30,
  error_params = list(range = 4.0),
  seed = 202604L
)
maize_alpha_trial <- td_maize$data
maize_alpha_trial$yield_tha <- round(maize_alpha_trial$y, 4)
attr(maize_alpha_trial, "dgp_truth") <- list(
  mu = 7.40,
  effects = trt_maize$effects,
  alpha_class = des_maize$metadata$alpha_class,
  covariance = "exp(sigma2=0.25, nugget=0.30, range=4.0)"
)
save(maize_alpha_trial, file = "data/maize_alpha_trial.rda", compress = "bzip2")

# 3. Sorghum 6x8 Incomplete Row-Column Trial with Spatial Waterlogging Missingness
fld_sorg <- create_field_grid(6, 8, row_spacing = 2.0, col_spacing = 1.0)
trt_sorg <- define_treatments(
  n_treatments = 6,
  effects = c(-0.30, -0.30, 0.0, 0.0, 0.30, 0.30),
  labels = paste0("G", 1:6)
)
des_sorg <- design_row_column(fld_sorg, trt_sorg, seed = 202605L)
td_sorg <- simulate_trial_data(
  des_sorg,
  mu = 3.80,
  trend_type = "quadratic",
  trend_params = list(beta_row = 0.4, beta_col = -0.2, gamma_rr = 0.3, gamma_cc = 0.1),
  error_type = "ar1xar1",
  sigma2 = 0.12,
  nugget = 0.25,
  error_params = list(rho_row = 0.60, rho_col = 0.45),
  prop_miss = 0.125,
  miss_mechanism = "MAR_spatial",
  miss_params = list(epicenter = c(2.0, 2.0), radius_scale = 2.5),
  seed = 202606L
)
sorghum_missing_trial <- td_sorg$data
sorghum_missing_trial$yield_tha <- round(sorghum_missing_trial$y, 4)
attr(sorghum_missing_trial, "dgp_truth") <- list(
  mu = 3.80,
  effects = trt_sorg$effects,
  prop_miss = 0.125,
  miss_mechanism = "MAR_spatial"
)
save(sorghum_missing_trial, file = "data/sorghum_missing_trial.rda", compress = "bzip2")

cat("Generated 3 curated benchmark datasets in data/.\n")
