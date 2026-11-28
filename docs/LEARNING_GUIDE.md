# Learn AgriDesignBench Visually in 10 Minutes (R, Python & Other Packages)

Welcome to the step-by-step visual tutorial for **AgriDesignBench** (`v0.2.0`). This guide uses plain language, diagrams, shapes, plots, tables, R code, and Python code so anyone—from agronomy students to biometricians—can learn modern experimental benchmarking quickly.

> **Interactive Explorer:** Open [docs/index.html](index.html) in any browser to play interactively with all 8 field layouts, soil gradients, spatial covariance kernels, benchmark charts, and copy-ready code!

---

## 1. The Big Idea: Six Decoupled Stages

Many studies accidentally mix up **design efficiency** (how well a layout separates treatment contrasts) with **model efficiency** (how well a statistical estimator removes soil heterogeneity). `AgriDesignBench` cleanly separates them into six stages:

![Six-Stage Architecture](../figures/art_pipeline_architecture.svg)

---

## 2. Shapes, Art & Blocking Geometry: Choosing the Right Layout

Why do different field designs use different plot **shapes** and **borders**? Soil fertility rarely stays flat across a field—two neighboring plots are more alike than plots far apart. Blocking groups neighboring plots together so treatment comparisons happen *within* uniform micro-zones.

![Design Shapes Gallery](../figures/art_design_shapes_gallery.svg)

| Design | Generator in R | Best Field Shape | What Shapes Mean | Watch Out For |
|---|---|---|---|---|
| **CRD** | `design_crd()` | Uniform greenhouse / lab | No block boundaries; pure scatter | Inflated error under soil gradients |
| **RCBD (Row/Col)** | `design_rcbd()` | Strong 1D gradient | 1D strips perpendicular to gradient | Weak if gradient tilts $90^\circ$ |
| **RCBD (Compact)** | `design_rcbd(..., "compact")` | Unknown / diagonal gradient | Near-square contiguous blocks | Wastes df if blocks are homogeneous |
| **Latin Square** | `design_latin_square()` | $t \times t$ grid, 2 gradients | Every treatment once per row & col | Restricted to $N = t^2$ unless replicated |
| **Row-Column F-Square** | `design_row_column()` | $R \times C$ where $t \mid R, C$ | Balanced counts in rows & cols | Distinct from Latin squares when $R \neq t$ |
| **BIBD** | `design_bibd()` | Small blocks ($k < t$) | Every pair co-occurs $\lambda$ times | Existence governed by Fisher & BRC checks |
| **Alpha-Lattice** | `design_alpha_lattice()` | Breeding trials ($v = s \cdot k$) | Nested super-reps + compact sub-blocks | Requires valid factorable $v = s \cdot k$ |
| **Spatial Optimal** | `design_spatial_optimal()` | Strong autocorrelation | GLS A-optimal checkerboard + pool | Needs `epsilon_pool` safeguard! |

---

## 3. Soil Surfaces, Heatmaps & Spatial Covariance

In Stage 3, `AgriDesignBench` generates realistic trial surfaces via $Y_{ij} = \mu + \tau_k + f(x_i, y_j) + \varepsilon_{ij}$:

![Spatial Surfaces and Kernels Gallery](../figures/art_spatial_surfaces_and_kernels.svg)

---

## 4. Python Visual Output & Statsmodels Integration

The Python companion (`python/agridesignbench_learn.py`) mirrors the field art and Monte Carlo benchmark plots using `matplotlib` and `statsmodels`:

![Python RCBD Layout and Yield Surface](../figures/python_rcbd_surface.svg)
![Python Suite A Spatial Benchmark](../figures/python_suiteA_spatial.svg)

---

## 4. What 1,000 Monte Carlo Trials Taught Us (Tables & Graphs)

| Scenario | Strategy | RMSE (MCSE) | Relative Eff. | Type I / Power | 95% Coverage | Lesson |
|---|---|---:|---:|---:|---:|---|
| **Suite B ($6 \times 6$ Spatial)** | `CRD :: OLS` | `0.533 (0.006)` | `1.00x` | `0.048` / `75.4%` | `0.950` | Exact Type I, low precision |
| **Suite B ($6 \times 6$ Spatial)** | `LSD_Single :: OLS` | `0.415 (0.004)` | `1.66x` | `0.050` / `91.3%` | `0.949` | Exact calibration on small grid |
| **Suite B ($6 \times 6$ Spatial)** | `LSD_Single :: Spatial_AR1` | `0.385 (0.004)` | `1.92x` | **`0.098`** / `95.8%` | `0.931` | **Warning:** `ModSE/EmpSE = 0.902`, liberal Type I! |
| **Suite A ($12 \times 12$ Spatial)** | `RowCol_FSq :: Spatial_AR1` | `0.193 (0.002)` | **`2.09x`** | `0.045` / **`98.4%`** | `0.948` | Best power + exact Type I (`ModSE/EmpSE = 0.999`) |
| **Suite C (15% MAR Pocket)** | `RowCol_FSq :: Spatial_AR1` | `0.225 (0.002)` | **`3.65x`** | `—` / **`94.1%`** | `0.951` | Recovers spatial pocket information cleanly |
| **Suite C ($t_4$ + $45^\circ$ Aniso)** | `RCBD_Compact :: LMM` | `0.230 (0.003)` | **`1.39x`** | `—` / `90.5%` | `0.950` | Compact blocks match spatial REML robustness |

---

## 5. Run in R, Python & Other Packages (Easy Side-by-Side)

### R (Native One-Line Plotting & Analysis)

```r
library(AgriDesignBench)
fld <- create_field_grid(6, 6)
des <- design_rcbd(fld, 6, orientation = "compact", seed = 102)
td  <- simulate_trial_data(des, trend_type = "linear", error_type = "ar1xar1",
                           error_params = list(rho_row = 0.7, rho_col = 0.5),
                           prop_miss = 0.10, miss_mechanism = "MAR_spatial", seed = 202)

plot(des)                            # Geometric shapes & block borders
plot(td, which = "surface", layer = "y")  # Heatmap + contours + missing plots
to_ggplot(td, layer = "y")           # Optional ggplot2 output
fit <- fit_design_model(td, "gls_ar1xar1")
estimate_contrasts(fit)$table
```

See [examples/quickstart_r.R](../examples/quickstart_r.R) and [examples/cross_package_ecosystem.R](../examples/cross_package_ecosystem.R) for **`lme4`**, **`lmerTest`**, **`nlme`**, **`glmmTMB`**, **`emmeans`**, **`SpATS`**, **`desplot`**, and **`knitr`**.

### Python (`numpy`, `pandas`, `scipy`, `statsmodels`, `matplotlib`)

```bash
python examples/quickstart_python.py
```

See [python/agridesignbench_learn.py](../python/agridesignbench_learn.py) and [examples/r_python_bridge.py](../examples/r_python_bridge.py) for `MixedLM`, `GLS`, `matplotlib` shape art, and `rpy2` / CSV bridges.
