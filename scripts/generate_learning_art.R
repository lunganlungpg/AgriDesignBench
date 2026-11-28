# ==============================================================================
# Educational Field Art, Spatial Gallery & Architecture SVG Generator
# Generates pedagogical vector SVG diagrams in figures/ using AgriDesignBench
# ==============================================================================

if (requireNamespace("AgriDesignBench", quietly = TRUE)) {
  library(AgriDesignBench)
} else {
  r_files <- sort(list.files("R", pattern = "\\.R$", full.names = TRUE))
  for (f in r_files) {
    if (!grepl("data\\.R$", f)) source(f, encoding = "UTF-8")
  }
}

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# 1. Design Geometry & Shapes Art Gallery (6 competing field layouts)
fld6 <- create_field_grid(6, 6)
trt6 <- define_treatments(6, effects = c(-0.5, -0.3, -0.1, 0.1, 0.3, 0.5))
fld12 <- create_field_grid(12, 12)

d_crd <- design_crd(fld6, trt6, seed = 101)
d_rcbd_row <- design_rcbd(fld6, trt6, orientation = "row", seed = 102)
d_rcbd_cmp <- design_rcbd(fld6, trt6, orientation = "compact", seed = 103)
d_lsd <- design_latin_square(fld6, trt6, seed = 104)
d_rc_fsq <- design_row_column(fld12, trt6, seed = 105)
d_sp_opt <- design_spatial_optimal(
  fld6, trt6,
  cor_model = "ar1xar1",
  cor_params = list(rho_row = 0.7, rho_col = 0.6, nugget = 0.15),
  n_starts = 6L, max_iter = 250L, seed = 106
)

grDevices::svg("figures/art_design_shapes_gallery.svg", width = 13.5, height = 8.4)
plot_design_comparison_art(
  list(
    "1. CRD (Random Scatter)" = d_crd,
    "2. RCBD Row Blocks (1x6)" = d_rcbd_row,
    "3. RCBD Compact Blocks (2x3)" = d_rcbd_cmp,
    "4. Latin Square (6x6 Orthogonal)" = d_lsd,
    "5. Row-Column F-Square (12x12)" = d_rc_fsq,
    "6. Spatial Optimal (GLS + Pool)" = d_sp_opt
  ),
  show_shapes = TRUE
)
grDevices::dev.off()

# 2. Spatial Fertility Trends, Covariance Kernels, & Missingness Gallery
fld10 <- create_field_grid(10, 10)
trt4 <- define_treatments(4, effects = c(-0.6, -0.2, 0.2, 0.6))
d_demo <- design_rcbd(fld10, trt4, orientation = "compact", seed = 201)

td_lin <- simulate_trial_data(
  d_demo, trend_type = "linear",
  trend_params = list(beta_row = 2.0, beta_col = 0.8),
  error_type = "independent", sigma2 = 0.2, seed = 202
)
td_hot <- simulate_trial_data(
  d_demo, trend_type = "hotspot",
  error_type = "independent", sigma2 = 0.2, seed = 203
)
td_sin <- simulate_trial_data(
  d_demo, trend_type = "sinusoidal",
  error_type = "ar1xar1", error_params = list(rho_row = 0.75, rho_col = 0.6),
  sigma2 = 0.5, nugget = 0.15, seed = 204
)
td_miss <- simulate_trial_data(
  d_demo, trend_type = "step",
  error_type = "anisotropic",
  error_params = list(range = 3.5, angle = 45, ratio = 3.0),
  sigma2 = 0.8, nugget = 0.15,
  prop_miss = 0.16, miss_mechanism = "MAR_spatial", seed = 205
)

grDevices::svg("figures/art_spatial_surfaces_and_kernels.svg", width = 13.5, height = 8.4)
old_par <- graphics::par(no.readonly = TRUE)
graphics::par(mfrow = c(2L, 3L))
plot_field_surface(td_lin, layer = "trend", main = "A. Linear Soil Fertility Gradient")
plot_field_surface(td_hot, layer = "trend", main = "B. Localized Soil Hotspot Surface")
plot_field_surface(td_sin, layer = "y", main = "C. Sinusoidal Trend + AR(1)xAR(1) Y")
plot_field_surface(td_miss, layer = "error", main = "D. 45-Deg Anisotropic Error + MAR Pocket")
plot_covariance_heatmap(
  build_covariance_matrix(fld6, "ar1xar1", nugget = 0.15,
                          params = list(rho_row = 0.75, rho_col = 0.6)),
  type = "correlation",
  main = "E. Separable AR(1)xAR(1) Matrix (6x6)"
)
plot_covariance_heatmap(td_miss$cov_spec, type = "variogram", field = fld10,
                        main = "F. Anisotropic Correlation vs Distance")
graphics::par(old_par)
grDevices::dev.off()

# 3. Clean Architectural Vector Diagram (6-Stage Pipeline Graph)
svg_arch <- paste(
  '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1180 430" font-family="Segoe UI, Roboto, Arial, sans-serif">',
  '<defs>',
  '  <linearGradient id="bgGrad" x1="0" y1="0" x2="1" y2="1">',
  '    <stop offset="0%" stop-color="#f8fafc"/>',
  '    <stop offset="100%" stop-color="#ecfdf5"/>',
  '  </linearGradient>',
  '  <marker id="arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">',
  '    <path d="M 0 1 L 10 5 L 0 9 z" fill="#0f766e"/>',
  '  </marker>',
  '</defs>',
  '<rect width="1180" height="430" rx="16" fill="url(#bgGrad)" stroke="#cbd5e1" stroke-width="1.5"/>',
  '<text x="590" y="38" text-anchor="middle" font-size="20" font-weight="700" fill="#0f172a">AgriDesignBench: Six Decoupled Experimental Benchmarking Stages</text>',
  '<text x="590" y="60" text-anchor="middle" font-size="12.5" fill="#475569">Separates Design Geometry &amp; Randomization from Spatial Error Simulation, Statistical Estimation, and Monte Carlo Evaluation</text>',
  # Row 1 cards (Stages 1-3)
  '<rect x="35" y="90" width="335" height="130" rx="12" fill="#ffffff" stroke="#0284c7" stroke-width="2"/>',
  '<circle cx="62" cy="118" r="14" fill="#0284c7"/><text x="62" y="123" text-anchor="middle" font-size="13" font-weight="700" fill="#ffffff">1</text>',
  '<text x="86" y="123" font-size="15" font-weight="700" fill="#0f172a">Field Geometry &amp; Treatments</text>',
  '<text x="52" y="148" font-size="12" fill="#334155">Grid R x C, spacing (dr, dc), Rook/Queen graph</text>',
  '<text x="52" y="168" font-size="11.5" font-family="Consolas, monospace" fill="#0369a1">create_field_grid(), define_treatments()</text>',
  '<text x="52" y="196" font-size="11" fill="#64748b">Shapes: serpentine, irregular masks, tau effects</text>',
  '<line x1="370" y1="155" x2="416" y2="155" stroke="#0f766e" stroke-width="2.5" marker-end="url(#arrow)"/>',

  '<rect x="422" y="90" width="335" height="130" rx="12" fill="#ffffff" stroke="#059669" stroke-width="2"/>',
  '<circle cx="449" cy="118" r="14" fill="#059669"/><text x="449" y="123" text-anchor="middle" font-size="13" font-weight="700" fill="#ffffff">2</text>',
  '<text x="473" y="123" font-size="15" font-weight="700" fill="#0f172a">Design &amp; Randomization</text>',
  '<text x="439" y="148" font-size="12" fill="#334155">CRD, RCBD, LSD, RowCol, BIBD, Alpha, SpatialOpt</text>',
  '<text x="439" y="168" font-size="11.5" font-family="Consolas, monospace" fill="#047857">design_rcbd(), design_spatial_optimal()</text>',
  '<text x="439" y="196" font-size="11" fill="#64748b">Validates C_trt, A/D-efficiency &amp; isotopy sampling</text>',
  '<line x1="757" y1="155" x2="803" y2="155" stroke="#0f766e" stroke-width="2.5" marker-end="url(#arrow)"/>',

  '<rect x="809" y="90" width="335" height="130" rx="12" fill="#ffffff" stroke="#d97706" stroke-width="2"/>',
  '<circle cx="836" cy="118" r="14" fill="#d97706"/><text x="836" y="123" text-anchor="middle" font-size="13" font-weight="700" fill="#ffffff">3</text>',
  '<text x="860" y="123" font-size="15" font-weight="700" fill="#0f172a">Spatial Field Simulation</text>',
  '<text x="826" y="148" font-size="12" fill="#334155">Y_ij = mu + tau_k + f(x,y) + eps_ij + missing</text>',
  '<text x="826" y="168" font-size="11.5" font-family="Consolas, monospace" fill="#b45309">simulate_trial_data(), build_covariance_matrix()</text>',
  '<text x="826" y="196" font-size="11" fill="#64748b">8 PD kernels (AR1, Exp, Gaus, Aniso, NS), MCAR/MAR</text>',

  # Connector arrow down from Stage 3 to Stage 4
  '<path d="M 976 220 L 976 244 L 202 244 L 202 262" fill="none" stroke="#0f766e" stroke-width="2.5" marker-end="url(#arrow)"/>',

  # Row 2 cards (Stages 4-6)
  '<rect x="35" y="268" width="335" height="130" rx="12" fill="#ffffff" stroke="#7c3aed" stroke-width="2"/>',
  '<circle cx="62" cy="296" r="14" fill="#7c3aed"/><text x="62" y="301" text-anchor="middle" font-size="13" font-weight="700" fill="#ffffff">4</text>',
  '<text x="86" y="301" font-size="15" font-weight="700" fill="#0f172a">Statistical Model Fitting</text>',
  '<text x="52" y="326" font-size="12" fill="#334155">OLS strata, REML LMM, AR1xAR1+nugget, 2D P-spline</text>',
  '<text x="52" y="346" font-size="11.5" font-family="Consolas, monospace" fill="#6d28d9">fit_design_model(), check_model_compatibility()</text>',
  '<text x="52" y="374" font-size="11" fill="#64748b">Connectedness checks + Kenward-Roger 1997 matrix</text>',
  '<line x1="370" y1="333" x2="416" y2="333" stroke="#0f766e" stroke-width="2.5" marker-end="url(#arrow)"/>',

  '<rect x="422" y="268" width="335" height="130" rx="12" fill="#ffffff" stroke="#db2777" stroke-width="2"/>',
  '<circle cx="449" cy="296" r="14" fill="#db2777"/><text x="449" y="301" text-anchor="middle" font-size="13" font-weight="700" fill="#ffffff">5</text>',
  '<text x="473" y="301" font-size="15" font-weight="700" fill="#0f172a">Contrasts &amp; Diagnostics</text>',
  '<text x="439" y="326" font-size="12" fill="#334155">Pairwise / control / Helmert + residual checks</text>',
  '<text x="439" y="346" font-size="11.5" font-family="Consolas, monospace" fill="#be185d">estimate_contrasts(), diagnose_fit()</text>',
  '<text x="439" y="374" font-size="11" fill="#64748b">KR df, Holm/BH p-adj, Moran I, Shapiro, BF</text>',
  '<line x1="757" y1="333" x2="803" y2="333" stroke="#0f766e" stroke-width="2.5" marker-end="url(#arrow)"/>',

  '<rect x="809" y="268" width="335" height="130" rx="12" fill="#ffffff" stroke="#dc2626" stroke-width="2"/>',
  '<circle cx="836" cy="296" r="14" fill="#dc2626"/><text x="836" y="301" text-anchor="middle" font-size="13" font-weight="700" fill="#ffffff">6</text>',
  '<text x="860" y="301" font-size="15" font-weight="700" fill="#0f172a">Monte Carlo Benchmark &amp; Viz</text>',
  '<text x="826" y="326" font-size="12" fill="#334155">CRN L Ecuyer-CMRG streams, MCSE, S3 plot tools</text>',
  '<text x="826" y="346" font-size="11.5" font-family="Consolas, monospace" fill="#b91c1c">run_benchmark(), plot_field_layout(), to_ggplot()</text>',
  '<text x="826" y="374" font-size="11" fill="#64748b">RMSE, Type I, Power, Coverage, RE, HTML + Python</text>',
  '</svg>',
  sep = "\n"
)
writeLines(svg_arch, "figures/art_pipeline_architecture.svg", useBytes = TRUE)

cat("Generated art_design_shapes_gallery.svg, art_spatial_surfaces_and_kernels.svg, and art_pipeline_architecture.svg.\n")
