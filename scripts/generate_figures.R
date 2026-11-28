# ==============================================================================
# Publication-Quality SVG Figure Generator for AgriDesignBench Benchmarks
# Reads results/suite*_summary.csv and creates vector SVG figures in figures/
# ==============================================================================

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

save_svg_safe <- function(path, width = 9.5, height = 5.5, expr) {
  grDevices::svg(path, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  eval.parent(substitute(expr))
}

plot_metric_panel <- function(df, scenarios_keep, scenario_labels, metric_col,
                              mcse_col = NULL, ylab_txt, title_txt,
                              ref_line = NULL, out_file) {
  sub <- df[df$scenario %in% scenarios_keep, , drop = FALSE]
  if (nrow(sub) == 0L) return(invisible(NULL))

  strats <- unique(sub$strategy)
  n_sc <- length(scenarios_keep)
  n_st <- length(strats)

  mat <- matrix(NA_real_, nrow = n_st, ncol = n_sc)
  err_mat <- matrix(0, nrow = n_st, ncol = n_sc)
  for (i in seq_len(n_st)) {
    for (j in seq_len(n_sc)) {
      row_ij <- sub[sub$strategy == strats[i] & sub$scenario == scenarios_keep[j], , drop = FALSE]
      if (nrow(row_ij) == 1L) {
        mat[i, j] <- row_ij[[metric_col]]
        if (!is.null(mcse_col) && !is.na(row_ij[[mcse_col]])) {
          err_mat[i, j] <- 1.96 * row_ij[[mcse_col]]
        }
      }
    }
  }

  pal <- c("#1f77b4", "#2ca02c", "#17becf", "#ff7f0e", "#d62728",
           "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#393b79")
  cols <- pal[seq_len(n_st)]

  ylim_max <- max(mat + err_mat, ref_line, na.rm = TRUE) * 1.15
  ylim_min <- min(0, min(mat - err_mat, na.rm = TRUE) * 1.05)

  save_svg_safe(out_file, width = 10.5, height = 5.8, {
    graphics::par(mar = c(6.5, 4.8, 3.2, 13.5), xpd = NA)
    bp <- graphics::barplot(
      mat, beside = TRUE, col = cols, border = NA,
      names.arg = scenario_labels, las = 1,
      ylim = c(ylim_min, ylim_max), ylab = ylab_txt,
      main = title_txt, cex.main = 1.1, cex.axis = 0.9, cex.names = 0.95
    )
    graphics::grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
    graphics::barplot(
      mat, beside = TRUE, col = cols, border = NA, add = TRUE,
      names.arg = rep("", n_sc), axes = FALSE
    )
    if (!is.null(mcse_col)) {
      graphics::segments(bp, mat - err_mat, bp, mat + err_mat, lwd = 1.2, col = "#111827")
    }
    if (!is.null(ref_line)) {
      graphics::par(xpd = FALSE)
      graphics::abline(h = ref_line, lty = 2, lwd = 1.5, col = "#DC2626")
      graphics::par(xpd = NA)
    }
    graphics::legend(
      x = max(bp) + 1.2, y = ylim_max, legend = strats,
      fill = cols, border = NA, bty = "n", cex = 0.78
    )
  })
}

# Suite A plots
if (file.exists("results/suiteA_12x12_summary.csv")) {
  dfA <- utils::read.csv("results/suiteA_12x12_summary.csv", stringsAsFactors = FALSE)
  plot_metric_panel(
    dfA,
    c("A2_Homog_Alt", "A4_Linear_Alt", "A6_Spatial_Alt"),
    c("Homogeneous", "Linear Gradient", "Spatial AR(1)xAR(1)"),
    "rmse", "rmse_mcse", "Average Pairwise RMSE",
    "Suite A (12x12, N=144): Contrast Estimation RMSE (M=1,000, +/-1.96 MCSE)",
    out_file = "figures/suiteA_rmse.svg"
  )
  plot_metric_panel(
    dfA,
    c("A1_Homog_Null", "A3_Linear_Null", "A5_Spatial_Null"),
    c("Homogeneous Null", "Linear Gradient Null", "Spatial AR(1) Null"),
    "global_type1_error", "global_rejection_mcse", "Empirical Global Type I Error",
    "Suite A (12x12, N=144): Type I Error Calibration at alpha = 0.05",
    ref_line = 0.05, out_file = "figures/suiteA_type1_error.svg"
  )
  plot_metric_panel(
    dfA,
    c("A2_Homog_Alt", "A4_Linear_Alt", "A6_Spatial_Alt"),
    c("Homogeneous", "Linear Gradient", "Spatial AR(1)xAR(1)"),
    "global_power", "global_rejection_mcse", "Empirical Global Power",
    "Suite A (12x12, N=144): Statistical Power (M=1,000)",
    out_file = "figures/suiteA_power.svg"
  )
}

# Suite B plots
if (file.exists("results/suiteB_6x6_summary.csv")) {
  dfB <- utils::read.csv("results/suiteB_6x6_summary.csv", stringsAsFactors = FALSE)
  plot_metric_panel(
    dfB,
    c("B2_Homog_Alt", "B4_Linear_Alt", "B6_Spatial_Alt"),
    c("Homogeneous", "Linear Gradient", "Spatial AR(1)xAR(1)"),
    "rmse", "rmse_mcse", "Average Pairwise RMSE",
    "Suite B (6x6, N=36): Contrast Estimation RMSE (M=1,000, +/-1.96 MCSE)",
    out_file = "figures/suiteB_rmse.svg"
  )
  plot_metric_panel(
    dfB,
    c("B1_Homog_Null", "B3_Linear_Null", "B5_Spatial_Null"),
    c("Homogeneous Null", "Linear Gradient Null", "Spatial AR(1) Null"),
    "global_type1_error", "global_rejection_mcse", "Empirical Global Type I Error",
    "Suite B (6x6, N=36): Small-Sample Type I Error Calibration (KR vs OLS)",
    ref_line = 0.05, out_file = "figures/suiteB_type1_error.svg"
  )
}

# Suite C plots
if (file.exists("results/suiteC_robustness_summary.csv")) {
  dfC <- utils::read.csv("results/suiteC_robustness_summary.csv", stringsAsFactors = FALSE)
  plot_metric_panel(
    dfC,
    c("C1_Miss15_MCAR", "C2_Miss15_MAR_Spatial", "C3_HeavyTail_Aniso", "C4_Nonstationary_Het"),
    c("15% MCAR", "15% MAR Pocket", "t4 + Anisotropic", "Nonstationary + Het"),
    "ci_coverage", "ci_coverage_mcse", "95% CI Empirical Coverage",
    "Suite C (12x12 Robustness): CI Coverage Under Missingness & Misspecification",
    ref_line = 0.95, out_file = "figures/suiteC_coverage.svg"
  )
  plot_metric_panel(
    dfC,
    c("C1_Miss15_MCAR", "C2_Miss15_MAR_Spatial", "C3_HeavyTail_Aniso", "C4_Nonstationary_Het"),
    c("15% MCAR", "15% MAR Pocket", "t4 + Anisotropic", "Nonstationary + Het"),
    "rmse", "rmse_mcse", "Average Pairwise RMSE",
    "Suite C (12x12 Robustness): Contrast Estimation RMSE Under Stress",
    out_file = "figures/suiteC_rmse.svg"
  )
}

cat("Generated available SVG benchmark figures in figures/.\n")
