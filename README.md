# AgriDesignBench

**A Reproducible R Framework (with Visual Art, Interactive HTML Explorer & Python Companion) for Benchmarking Agricultural Experimental Designs**

[![R-CMD-check](https://github.com/lunganlungpg/AgriDesignBench/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/lunganlungpg/AgriDesignBench/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE.md)

`AgriDesignBench` is a research-grade R package—paired with built-in geometric field plots (`plot_field_layout()`, `plot_field_surface()`, `plot_design_comparison_art()`, `to_ggplot()`), an interactive HTML learning studio (`docs/index.html`), and a Python companion toolkit (`python/`)—for generating mathematically validated agricultural experimental layouts, simulating realistic heterogeneous and spatially correlated field conditions, fitting classical, mixed-effects, and spatial statistical models, and benchmarking competing design-by-analysis strategies via Common-Random-Numbers (CRN) Monte Carlo simulation.

![AgriDesignBench Six-Stage Architecture](figures/art_pipeline_architecture.svg)

---

## Visual Learning Studio & Ecosystem Integrations

New to agricultural experimental design? Start with our visual tutorials:

* **Interactive Visual Explorer ([docs/index.html](docs/index.html)):** Open in any browser for live treatment shapes & block-boundary art, interactive soil heatmaps, 2D spatial kernel footprints, filterable benchmark tables, and copy-ready code across **R**, **Python**, **Julia**, and **SAS**.
* **10-Minute Illustrated Tutorial ([docs/LEARNING_GUIDE.md](docs/LEARNING_GUIDE.md)):** Plain-language walkthrough connecting shapes, gradients, and statistical models.
* **Python Companion ([python/](python/)) & Cross-Package Recipes ([examples/](examples/)):** Ready-to-run tutorials for `ggplot2`, `lme4`, `glmmTMB`, `emmeans`, `SpATS`, `desplot`, `statsmodels`, `matplotlib`, and `rpy2`.

![Experimental Design Shapes and Blocking Art](figures/art_design_shapes_gallery.svg)

---

## Core Architecture (Six Decoupled Stages)

`AgriDesignBench` separates **design efficiency** from **model-fitting efficiency** and **randomization validity** across six modular pipeline stages:

1. **Field Geometry (`create_field_grid()`, `compute_adjacency()`)**: Configurable $R \times C$ lattices with physical plot spacing $(\Delta_r, \Delta_c)$, serpentine/row-major/column-major plot numbering, irregular masks, and Rook/Queen spatial contiguity graphs.
2. **Experimental Design & Randomization**:
   - `design_crd()` — Completely Randomized Design (equal or custom replication).
   - `design_rcbd()` — Randomized Complete Block Design with explicit contiguous rectangular block tiling (`"row"`, `"col"`, `"compact"`), preventing silent wrap-around blocks.
   - `design_latin_square()` — Single $t \times t$ Latin squares and explicit `m_r x m_c` replicated squares, sampled uniformly across **all isotopy classes** via block-boundary unbiased Jacobson–Matthews (1996) MCMC.
   - `design_row_column()` — Balanced Frequency Squares ($F(R, C; t)$) and A-optimal connected incomplete/Youden Row-Column designs, strictly distinct from Latin squares.
   - `design_bibd()` — Balanced Incomplete Block Designs with all five algebraic checks, Bruck–Ryser–Chowla symmetric existence verification, and exact $N N^T = (r-\lambda)I_v + \lambda J_v$ validation.
   - `design_alpha_lattice()` — Resolvable $\alpha(0,1)$ and $\alpha(0,1,2)$ designs ($v = s \cdot k$) with contiguous spatial replicate and incomplete-block mapping.
   - `design_spatial_optimal()` — GLS A-optimal spatial treatment allocation via simulated annealing with explicit `"epsilon_pool"` randomization safeguards (multi-partition pool + symmetry reflections + $S_t$ label permutation).
3. **Field Simulation Engine (`evaluate_field_trend()`, `build_covariance_matrix()`, `simulate_spatial_errors()`, `simulate_missing_plots()`)**:
   - Six centered spatial fertility trends: `homogeneous`, `linear`, `quadratic`, `sinusoidal`, `hotspot`, and `step`.
   - Eight validated positive-definite covariance structures (`validate_covariance_matrix()`): `independent`, `ar1_row`, `ar1_col`, `ar1xar1` (separable Kronecker), `exp`, `gaus`, geometric `anisotropic`, and Paciorek–Schervish (2006) `nonstationary`, with nugget effects, plot-level heteroscedasticity, and standardized non-normal innovations (`gaussian`, `student_t`, `gamma_skewed`, `contaminated`).
   - Missing plot and crop failure mechanisms: `MCAR`, `MAR_spatial` (clustered pocket failure), and `MNAR_threshold`.
4. **Statistical Analysis Engine (`fit_design_model()`, `check_model_compatibility()`)**:
   - Enforces design-by-model structural compatibility while allowing explicit `allow_misspecified = TRUE` comparisons.
   - Supports Type III marginal linear models (`lm_crd`, `lm_rcbd`, `lm_lsd`, `lm_rowcol`, `lm_alpha_intra`), REML mixed-effects models (`lmm_block`, crossed `lmm_rowcol`), exact 2D separable $\text{AR}(1) \otimes \text{AR}(1)$ + nugget REML (`gls_ar1xar1`), isotropic/1D GLS (`gls_exp`, `gls_gaus`, `gls_ar1_row`), and 2D penalized P-splines (`spline_2d` via `mgcv`).
   - Performs pre-fit observed-design connectedness checks and reports convergence, boundary singularity, and disconnection rates explicitly without silent omission.
5. **Contrast Inference & Diagnostics (`estimate_contrasts()`, `diagnose_fit()`)**:
   - Computes pairwise, treatment-vs-control, Helmert, or custom contrast estimates, Kenward–Roger (1997) / Satterthwaite finite-sample degrees of freedom and scaled global $F$-tests, confidence intervals, and Holm/BH/Bonferroni p-values.
   - Evaluates Shapiro–Wilk normality, Brown–Forsythe variance homogeneity, Rook Moran's $I$ (raw and whitened residuals), outliers, and empirical semivariograms.
6. **Monte Carlo Benchmarking (`run_benchmark()`, `summarize_simulation_metrics()`, `format_benchmark_table()`)**:
   - Deterministic per-iteration L'Ecuyer-CMRG RNG streams for bitwise-identical sequential and parallel execution with Common Random Numbers across competing strategies.
   - Reports bias, MAE, RMSE, relative efficiency, `ModSE / EmpSE` calibration ratio, global Type I error / power, pairwise FPR / FWER / FNR, 95% CI coverage and width, convergence rates, runtime, and exact Monte Carlo Standard Errors (MCSEs) following Morris, White, & Crowther (2019).

---

## Installation

`AgriDesignBench` relies solely on base and recommended R packages (`stats`, `nlme`, `Matrix`, `mgcv`, `parallel`, `methods`, `utils`) in `Imports`, with optional adapters in `Suggests`.

```r
# From local source directory:
install.packages("AgriDesignBench", repos = NULL, type = "source")

# Or using remotes / devtools:
# remotes::install_github("lunganlungpg/AgriDesignBench")
```

---

## Quick Example

```r
library(AgriDesignBench)

fld <- create_field_grid(6, 6, row_spacing = 2, col_spacing = 1)
trt <- define_treatments(6, effects = c(-0.7, -0.7, 0, 0, 0.7, 0.7))

sc_spatial <- define_field_scenario(
  name = "Spatial_AR1",
  field = fld,
  treatments = trt,
  error_type = "ar1xar1",
  sigma2 = 1.0,
  nugget = 0.20,
  error_params = list(rho_row = 0.70, rho_col = 0.50)
)

strategies <- list(
  define_benchmark_strategy("CRD :: OLS", design_crd, model_type = "lm_crd"),
  define_benchmark_strategy("RCBD_Compact :: OLS", design_rcbd,
                            design_args = list(orientation = "compact"), model_type = "lm_rcbd"),
  define_benchmark_strategy("LSD_Single :: OLS", design_latin_square, model_type = "lm_lsd"),
  define_benchmark_strategy("LSD_Single :: Spatial_AR1", design_latin_square, model_type = "gls_ar1xar1")
)

bench <- run_benchmark(list(sc_spatial), strategies, n_iter = 200L, master_seed = 2026L)
format_benchmark_table(bench)

# Built-in geometric shapes layout, surface heatmap, & benchmark barplots
plot(d_lsd)
plot(bench, metric = "rmse")
```

![Spatial Surfaces and Covariance Kernels](figures/art_spatial_surfaces_and_kernels.svg)

---

## Key Empirical Findings (Suites A, B & C, $M = 1{,}000$ Iterations Each)

1. **Small-Grid Spatial GLS Optimism Bias (`Suite B`, $6 \times 6, N = 36$):** On small $6 \times 6$ grids, estimating a 4-parameter separable $\text{AR}(1) \otimes \text{AR}(1)$ + nugget model lowers RMSE ($0.385$ vs. $0.415$) relative to classical Latin Square OLS, **but underestimates standard errors ($\text{ModSE}/\text{EmpSE} \approx 0.90\text{–}0.92$) and inflates empirical Type I error to $0.089\text{–}0.129$** even with Kenward–Roger $df$. Classical `LSD_Single :: OLS` and `RowCol_6x6 :: OLS` retain exact $0.049\text{–}0.050$ Type I error and $0.951$ coverage.
2. **Design $\times$ Model Synergy at Larger Sample Sizes (`Suite A`, $12 \times 12, N = 144$):** At $N = 144$, REML variance estimation stabilizes ($\text{ModSE}/\text{EmpSE} \approx 0.99\text{–}1.01$, Type I error $\approx 0.045\text{–}0.051$). Combining balanced Row-Column F-square randomization with spatial AR(1)$\otimes$AR(1) REML achieves **$\text{RE} = 2.09\times$ and $98.4\%$ power** under spatial correlation (vs. $76.7\%$ for `CRD :: OLS`).
3. **Anisotropy & Missingness Robustness (`Suite C`, $12 \times 12, N = 144$):** Under $45^\circ$ diagonal anisotropy and heavy-tailed $t_4$ errors, compact $2\times 3$ RCBD blocks (`RCBD_Compact :: LMM`, $\text{RE} = 1.394$) outperform field-wide Row-Column OLS ($\text{RE} = 1.089$) and match separable spatial AR(1) ($\text{RE} = 1.376$). Under 15% spatially clustered `MAR_spatial` failure, `RowCol_FSq :: Spatial_AR1` achieves $\text{RE} = 3.65\times$ and $95.1\%$ CI coverage.

Visualizations generated in `figures/` (`suiteA_rmse.svg`, `suiteA_type1_error.svg`, `suiteA_power.svg`, `suiteB_rmse.svg`, `suiteB_type1_error.svg`, `suiteC_coverage.svg`, `suiteC_rmse.svg`).

---

## Bundled Benchmark Datasets

Three calibrated synthetic agricultural datasets with ground-truth DGP metadata are included in `data/` and reproducibly generated by `data-raw/prepare_datasets.R`:
- `wheat_rowcol_trial` — $12 \times 12$ balanced row-column nitrogen trial with linear gradient and $\text{AR}(1) \otimes \text{AR}(1)$ + nugget errors.
- `maize_alpha_trial` — $3 \times 12$ ($v = 12, k = 3, r = 3$) alpha(0,1)-lattice hybrid trial with hotspot heterogeneity and exponential covariance.
- `sorghum_missing_trial` — $6 \times 8$ row-column trial with 12.5% spatially clustered crop failure (`MAR_spatial`).

---

## Running Tests and Benchmark Studies

```r
# Run full automated test suite
source("tests/testthat.R")

# Reproduce Suite A (12x12), Suite B (6x6), and Suite C (Robustness) benchmarks
Rscript scripts/run_benchmark_study.R ALL
Rscript scripts/generate_figures.R
```

---

## References

- Butler, D. G., Smith, A. B., & Cullis, B. R. (2014). On the design of field experiments with correlated treatment effects. *JABES*, 19(4), 539–555.
- Cochran, W. G., & Cox, G. M. (1957). *Experimental Designs* (2nd ed.). Wiley.
- Gilmour, A. R., Cullis, B. R., & Verbyla, A. P. (1997). Accounting for natural and extraneous variation in the analysis of field experiments. *JABES*, 2(3), 269–293.
- Jacobson, M. T., & Matthews, P. (1996). Generating uniformly distributed random Latin squares. *Journal of Combinatorial Designs*, 4(6), 405–437.
- Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects from restricted maximum likelihood. *Biometrics*, 53(3), 983–997.
- Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine*, 38(11), 2074–2102.
- Paciorek, C. J., & Schervish, M. J. (2006). Spatial modelling using a new class of nonstationary covariance functions. *Environmetrics*, 17(5), 483–506.
- Patterson, H. D., & Williams, E. R. (1976). A new class of resolvable incomplete block designs. *Biometrika*, 63(1), 83–92.
- Rodríguez-Álvarez, M. X., Boer, M. P., van Eeuwijk, F. A., & Eilers, P. H. C. (2018). Correcting for spatial heterogeneity in plant breeding experiments with P-splines. *Spatial Statistics*, 23, 52–71.
