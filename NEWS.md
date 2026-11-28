# AgriDesignBench 0.2.1

* Switched visualization device assertions in `test-milestone8-visualization.R` from `grDevices::svg()` to `grDevices::pdf()` (and verified clean device restoration) for headless macOS runners without XQuartz/Cairo.

# AgriDesignBench 0.2.0

* Added built-in geometric layout, spatial surface, covariance, and benchmark visualization functions (`plot_field_layout()`, `plot_field_surface()`, `plot_covariance_heatmap()`, `plot_benchmark_metrics()`, `plot_design_comparison_art()`, optional `to_ggplot()` adapter, and S3 `plot()` methods for `agri_design`, `agri_trial_data`, `agri_cov`, and `agri_benchmark`).
* Added educational SVG field art, 6-stage pipeline architecture diagram, and spatial covariance gallery in `figures/`.
* Added standalone interactive HTML visual explorer and tutorial (`docs/index.html`) plus Python companion toolkit (`python/agridesignbench_learn.py`) and cross-package recipes (`examples/`).

# AgriDesignBench 0.1.2

* Resolved `brace_linter` finding in `evaluate_field_trend()`, removed deprecated `cyclocomp_linter` config override in `.lintr`, and updated CI `Run lintr` workflow to install the package before linting so `object_usage_linter` resolves package symbols cleanly.

# AgriDesignBench 0.1.1

* Improved cross-platform test stability in `test-milestone5-models.R` by using `nlme::glsControl(opt = "optim")` for the reference `corExp` fit on Linux (`nlminb` false-convergence avoidance).
* Updated `scripts/generate_rd.R` and regenerated `man/*.Rd` usage sections to wrap lines within 85 characters cleanly for `--as-cran`.
* Excluded `LICENSE.md` and `data-raw/` in `.Rbuildignore` and resolved unused local variables, compound semicolons, and long source lines for strict `lintr` and `codetools` checks.

# AgriDesignBench 0.1.0

* Initial release of the **AgriDesignBench** framework for reproducible benchmarking of agricultural experimental designs.
* Implemented seven validated experimental design generators with strict feasibility checks and randomization safeguards: `design_crd()`, `design_rcbd()`, `design_latin_square()` (including Jacobson-Matthews isotopy-complete MCMC and replicated squares), `design_row_column()` (F-squares and connected incomplete row-column), `design_bibd()` (five necessary conditions, Bruck-Ryser-Chowla verification, and exact $NN^T$ incidence checks), `design_alpha_lattice()`, and `design_spatial_optimal()` (`"epsilon_pool"` safeguarded GLS A-optimality).
* Added `create_field_grid()`, `evaluate_field_trend()`, `compute_adjacency()`, and `simulate_missing_plots()` (MCAR, `MAR_spatial`, `MNAR_threshold`).
* Added `build_covariance_matrix()`, `validate_covariance_matrix()`, and `simulate_spatial_errors()` covering eight covariance structures (independent, row/col 1D AR(1), separable AR(1)xAR(1), exponential, Gaussian, geometric anisotropic, and Paciorek-Schervish nonstationary) plus heteroscedasticity and non-normal innovations.
* Implemented `fit_design_model()`, `estimate_contrasts()`, and `diagnose_fit()` covering Type III marginal linear models, REML mixed-effects models (nested and crossed strata), exact 2D separable AR(1)xAR(1) + nugget spatial REML with Kenward-Roger (1997) finite-sample covariance and degrees-of-freedom adjustment, and 2D penalized P-splines (`mgcv`).
* Implemented `run_benchmark()`, `summarize_simulation_metrics()`, and `format_benchmark_table()` with deterministic per-iteration L'Ecuyer-CMRG parallel streams, Common Random Numbers, Monte Carlo Standard Errors, and explicit non-convergence accounting.
* Added three calibrated synthetic agricultural datasets (`wheat_rowcol_trial`, `maize_alpha_trial`, `sorghum_missing_trial`) and benchmark study pipelines.
