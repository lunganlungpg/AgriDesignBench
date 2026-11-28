# AgriDesignBench: A Reproducible Framework for Benchmarking Agricultural Experimental Designs Under Spatial Heterogeneity, Model Misspecification, and Missingness

**Authors:** Lunganlung P. G.  
**Affiliation:** Division of Agricultural Statistics, The Graduate School, ICAR–Indian Agricultural Research Institute, New Delhi, India  

---

## Abstract

Classical agricultural field-trial designs—including Completely Randomized Designs (CRD), Randomized Complete Block Designs (RCBD), Latin Squares (LSD), Row-Column designs, Balanced Incomplete Block Designs (BIBD), and resolvable $\alpha$-lattices—are routinely compared using idealized variance-factor criteria under homoscedastic, independent Gaussian errors. Under realistic agronomic conditions featuring linear or nonlinear soil fertility gradients, separable or anisotropic spatial autocorrelation, nonstationary residual variance, non-normal errors, and spatially clustered crop failures, design performance depends critically on the **interaction** between physical randomization structure and the fitted statistical model. We present **AgriDesignBench**, an open-source, reproducible R package implementing a six-stage Common-Random-Numbers (CRN) Monte Carlo benchmarking framework following the ADEMP protocol (Morris, White, & Crowther, 2019). The framework enforces strict algebraic and combinatorial feasibility rules, resolves stopping-time isotopy bias in Jacobson–Matthews Latin square randomization, provides randomization-safeguarded GLS A-optimal spatial allocations (`"epsilon_pool"`), and evaluates estimation, hypothesis-testing, interval-calibration, and convergence metrics with exact Monte Carlo Standard Errors (MCSEs). Using 1,000-iteration benchmark studies across $6 \times 6$ ($N=36$) and $12 \times 12$ ($N=144$) field grids as well as robustness stress scenarios, we demonstrate why lower RMSE alone is an insufficient selection criterion and show how small-sample spatial GLS adjustment without adequate degrees of freedom inflates Type I error relative to orthogonal Row-Column and Latin Square designs.

---

## 1. Introduction & Research Motivation

Agricultural field trials operate over spatially continuous land parcels exhibiting soil moisture gradients, micro-topography, tillage/irrigation striping, localized pest hotspots, and plot failures. Classical textbooks (Cochran & Cox, 1957) compare designs through canonical efficiency factors ($E_A, E_D$) derived from the reduced treatment information matrix $C_{\mathrm{trt}}$ under independent, identically distributed errors. However, real-world trial inference hinges on several interacting questions:
1. How do blocking orientation and spatial contiguity affect contrast precision under directional gradients?
2. When does post-hoc spatial statistical modeling (e.g., separable $\text{AR}(1) \otimes \text{AR}(1)$ REML or 2D penalized splines) compensate for a weaker randomization structure like CRD, and when does parameter estimation uncertainty inflate false-positive rates?
3. How do competing designs degrade under 15% random vs. spatially clustered missingness (`MAR_spatial`), heavy-tailed ($t_4$) errors, or nonstationary covariance misspecification?

---

## 2. Literature Review & Software Positioning

| Software / Method | Primary Focus | Spatial Error Simulation | Multi-Design Combinatorial Verification | Integrated ADEMP Benchmarking & KR Calibration |
|---|---|---|---|---|
| `agricolae` (de Mendiburu) | Agronomic layout generation & classical post-hoc tests | Minimal (`simulation.model`) | Basic standard templates | No |
| `blocksdesign` (Edmondson) | Algorithmic A-/D-optimal general block construction | No | Canonical efficiency factors | No |
| `FielDHub` (Aparicio et al.) | Visual Shiny & R layout generation for breeding trials | No | Lattice/RCBD/augmented layouts | No |
| `FieldSimR` (Werner, Gemenet, & Tolhurst, 2024) | Spatial & multi-environment trait simulation | Yes (AR1, spatial variation) | Delegates layout generation | No |
| `SpATS` (Rodríguez-Álvarez et al., 2018) | 2D P-spline spatial analysis | No | N/A (analysis only) | No |
| **AgriDesignBench** (Proposed) | Unified design, spatial simulation, estimation & benchmarking | 8 validated PD structures + non-normal & heteroscedastic | BRC/incidence checks, unbiased JM MCMC, connectedness | **Yes** (L'Ecuyer CRN, KR $df$, MCSEs, failure tracking) |

### Key Methodological Contributions
1. **Strict Separation of Design Efficiency from Model-Fitting Efficiency:** Competing `(Design, Model)` pairs are benchmarked on identical Common-Random-Numbers field realizations without confounding design geometry with estimator choice.
2. **Unbiased Isotopy-Complete Latin Square Sampling:** Stopping the Jacobson & Matthews (1996) Markov chain at the first proper state after burn-in introduces severe bias against high-intercalate squares (e.g., $Z_2 \times Z_2$ in $4 \times 4$). Accepting only at fixed Markov block boundaries restores exact uniformity across all isotopy classes.
3. **Randomization-Safeguarded Spatial Allocation:** Purely deterministic GLS A-optimal designs collapse randomization support to $t!$ symbol permutations. Our `"epsilon_pool"` safeguard samples from distinct spatial partitions within $(1+\epsilon)\Phi_A^*$, expands grid symmetry reflections, and permutes treatment labels uniformly.
4. **Equal-Resource Dual-Suite Protocol:** Resolves the infeasibility of placing a single order-6 Latin square on a $12 \times 12$ grid by evaluating both equal-resource replicated/F-square designs ($N = 144$) and native $6 \times 6$ squares ($N = 36$).

---

## 3. Mathematical Framework

### 3.1 Field Geometry and Data-Generating Model
On a rectangular or masked field lattice with $N \le R \cdot C$ active plots and physical dimensions $(\Delta_r, \Delta_c)$, plot $p$ at $(r_p, c_p)$ has centroid $x_p = (r_p - 0.5)\Delta_r$, $y_p = (c_p - 0.5)\Delta_c$. Observations follow:
$$Y_p = \mu + \tau_{k(p)} + f(x_p, y_p) + \varepsilon_p, \qquad \sum_{k=1}^t \tau_k = 0, \qquad \frac{1}{N}\sum_{p=1}^N f(x_p, y_p) = 0.$$

### 3.2 Design Generators & Feasibility Verification
- **CRD & Contiguous RCBD:** RCBD requires contiguous tiling $b_r b_c = t$, $b_r \mid R$, $b_c \mid C$.
- **Latin Square vs. Row-Column:** Single LSD requires $R = C = t$; $m_r \times m_c$ replicated squares require $R = m_r t, C = m_c t$. Balanced Row-Column F-squares $F(R, C; t)$ handle $t \mid R, t \mid C$, while incomplete Row-Column optimization enforces $\mathrm{rank}(C_{\mathrm{trt}}) = t - 1$.
- **BIBD & $\alpha$-Lattice:** BIBD verifies all five algebraic divisibility conditions, Fisher's $b \ge v$, Bruck–Ryser–Chowla for symmetric designs, and $N_{\mathrm{inc}} N_{\mathrm{inc}}^T = (r-\lambda)I_v + \lambda J_v$. $\alpha$-lattice requires $v = s k$, reports $\alpha(0,1)$ vs. $\alpha(0,1,2)$ concurrence, and maps blocks contiguously.
- **Spatially Optimized Allocation:** Minimizes $\Phi_A(D; V_0) = \frac{2}{t-1}\sum_{k=2}^t \lambda_k(C_{\mathrm{GLS}}(D))^{-1}$ using fast rank-2 swap updates within `"epsilon_pool"`.

### 3.3 Spatial Covariance Structures and Validation
All eight structures normalize marginal spatial correlation via $\Sigma = D_\sigma [(1-\psi)R(\theta) + \psi I_N] D_\sigma$: (1) Independent, (2) Row-direction AR(1), (3) Column-direction AR(1), (4) Separable $\text{AR}(1)\otimes\text{AR}(1)$, (5) Isotropic Exponential, (6) Isotropic Gaussian (with mandatory nugget conditioning guard), (7) Geometric Anisotropic, and (8) Paciorek & Schervish (2006) Nonstationary + Heteroscedastic. Non-normal errors transform unit-variance standardized $t_\nu$, Gamma, or contaminated normal innovations via $\boldsymbol{\varepsilon} = U^T \mathbf{z}$ where $\Sigma = U^T U$.

### 3.4 Analysis Models, Kenward–Roger Inference, and ADEMP Metrics
Models include Type III marginal OLS, single-stratum REML (`lmm_block`), crossed REML (`lmm_rowcol`), exact 2D separable $\text{AR}(1)\otimes\text{AR}(1)$ + nugget REML (`gls_ar1xar1`), isotropic/1D GLS, and 2D P-splines (`mgcv::gam`). Mixed and spatial models apply Kenward–Roger (1997) finite-sample covariance inflation $\Phi_A = \Phi + 2\Lambda$ and Satterthwaite/KR denominator $df$. Disconnected missing-plot realizations and optimizer failures are explicitly tracked via `estimable_rate` and `convergence_rate`.

---

## 4. Empirical Results — Suite B ($6 \times 6$ Grid, $N = 36, t = 6, r = 6, M = 1{,}000$)

Under $M = 1{,}000$ independent iterations per scenario ($\text{MCSE}(\alpha = 0.05) \approx 0.0069$):

| Scenario | Strategy | RMSE (MCSE) | RE vs CRD | ModSE/EmpSE | Type I Err / Power | 95% CI Cov (MCSE) |
|---|---|---|---|---|---|---|
| `B1_Homog_Null` | `CRD :: OLS` | 0.582 (0.006) | 1.000 | 0.995 | 0.050 (0.007) | 0.951 (0.003) |
| `B1_Homog_Null` | `CRD :: Spatial_AR1` | 0.618 (0.006) | 0.887 | 0.918 | **0.109 (0.010)** | 0.927 (0.004) |
| `B1_Homog_Null` | `LSD_Single :: OLS` | 0.580 (0.006) | 1.006 | 0.998 | 0.049 (0.007) | 0.951 (0.003) |
| `B1_Homog_Null` | `LSD_Single :: Crossed_LMM` | 0.576 (0.006) | 1.019 | 0.955 | 0.060 (0.008) | 0.941 (0.003) |
| `B1_Homog_Null` | `LSD_Single :: Spatial_AR1` | 0.605 (0.006) | 0.925 | 0.918 | **0.102 (0.010)** | 0.924 (0.003) |
| `B1_Homog_Null` | `RowCol_6x6 :: OLS` | 0.571 (0.006) | 1.039 | 1.018 | 0.049 (0.007) | 0.951 (0.003) |
| `B1_Homog_Null` | `SpatialOpt :: Spatial_AR1` | 0.611 (0.006) | 0.906 | 0.921 | **0.129 (0.011)** | 0.925 (0.004) |
| `B4_Linear_Alt` | `CRD :: OLS` | 1.004 (0.009) | 1.000 | 1.001 | 0.223 (0.013) | 0.951 (0.003) |
| `B4_Linear_Alt` | `RCBD_Row :: OLS` | 0.625 (0.006) | 2.579 | 0.985 | 0.589 (0.016) | 0.944 (0.003) |
| `B4_Linear_Alt` | `LSD_Single :: OLS` | 0.580 (0.006) | 2.999 | 0.998 | 0.639 (0.015) | 0.951 (0.003) |
| `B4_Linear_Alt` | `RowCol_6x6 :: OLS` | 0.571 (0.006) | 3.097 | 1.018 | 0.613 (0.015) | 0.951 (0.003) |
| `B5/B6_Spatial` | `CRD :: OLS` | 0.533 (0.006) | 1.000 | 0.998 | 0.048 / 0.754 | 0.950 (0.003) |
| `B5/B6_Spatial` | `CRD :: Spatial_AR1` | 0.437 (0.005) | 1.488 | 0.920 | **0.089** / 0.911 | 0.931 (0.003) |
| `B5/B6_Spatial` | `RCBD_Compact :: OLS` | 0.471 (0.005) | 1.282 | 0.998 | 0.050 / 0.869 | 0.949 (0.003) |
| `B5/B6_Spatial` | `LSD_Single :: OLS` | 0.415 (0.004) | 1.655 | 0.997 | **0.050** / 0.913 | 0.949 (0.003) |
| `B5/B6_Spatial` | `LSD_Single :: Spatial_AR1` | 0.385 (0.004) | 1.920 | 0.902 | **0.098** / 0.958 | 0.931 (0.003) |

**Key Small-Grid Finding:** On $6 \times 6$ grids ($N = 36$), `LSD_Single :: OLS` and `RowCol_6x6 :: OLS` achieve $1.65\times$–$3.10\times$ relative efficiency over CRD while maintaining exact nominal 0.050 Type I error and 0.951 CI coverage. Conversely, fitting a 4-parameter spatial $\text{AR}(1) \otimes \text{AR}(1)$ + nugget model (`gls_ar1xar1`) reduces RMSE ($0.385$ vs. $0.415$) at the severe cost of underestimating SEs ($\text{ModSE}/\text{EmpSE} \approx 0.90$–$0.92$), inflating empirical Type I error to $0.089$–$0.129$ and lowering 95% CI coverage to $\approx 0.924$–$0.931$—even under Kenward–Roger adjustment.

---

## 5. Empirical Results — Suite A ($12 \times 12$ Equal-Resource Grid, $N = 144, t = 6, r = 24, M = 1{,}000$)

Whereas $N = 36$ exposed severe small-sample spatial GLS Type I error inflation, increasing sample size to $N = 144$ stabilizes REML variance-parameter estimation ($\text{ModSE}/\text{EmpSE} \in [0.993, 1.010]$ across all models):

| Scenario | Strategy | RMSE (MCSE) | RE vs CRD | ModSE/EmpSE | Type I Err / Power | 95% CI Cov (MCSE) |
|---|---|---|---|---|---|---|
| `A1_Homog_Null` | `CRD :: OLS` | 0.288 (0.003) | 1.000 | 1.004 | 0.045 (0.007) | 0.953 (0.003) |
| `A1_Homog_Null` | `CRD :: Spatial_AR1` | 0.293 (0.003) | 0.969 | 1.010 | 0.049 (0.007) | 0.951 (0.003) |
| `A1_Homog_Null` | `CRD :: Spline_2D` | 0.292 (0.003) | 0.977 | 1.006 | 0.051 (0.007) | 0.951 (0.003) |
| `A1_Homog_Null` | `RowCol_FSq :: OLS` | 0.288 (0.003) | 1.003 | 1.005 | 0.048 (0.007) | 0.951 (0.003) |
| `A1_Homog_Null` | `RowCol_FSq :: Spatial_AR1` | 0.292 (0.003) | 0.973 | 1.008 | 0.051 (0.007) | 0.952 (0.003) |
| `A4_Linear_Alt` | `CRD :: OLS` | 0.468 (0.005) | 1.000 | 1.010 | 0.303 (0.015) | 0.953 (0.003) |
| `A4_Linear_Alt` | `RCBD_Col :: OLS` (misaligned) | 0.353 (0.004) | 1.763 | 0.990 | 0.519 (0.016) | 0.947 (0.003) |
| `A4_Linear_Alt` | `RCBD_Row :: OLS` (aligned) | 0.294 (0.003) | 2.532 | 0.996 | 0.715 (0.014) | 0.948 (0.003) |
| `A4_Linear_Alt` | `CRD :: Spline_2D` | 0.292 (0.003) | 2.578 | 1.006 | 0.750 (0.014) | 0.951 (0.003) |
| `A4_Linear_Alt` | `RepLSD_4x6x6 :: OLS` | 0.287 (0.003) | 2.669 | 1.009 | 0.707 (0.014) | 0.950 (0.003) |
| `A4_Linear_Alt` | `RowCol_FSq :: OLS` | 0.288 (0.003) | 2.648 | 1.005 | **0.755 (0.014)** | 0.951 (0.003) |
| `A5/A6_Spatial` | `CRD :: OLS` | 0.278 (0.003) | 1.000 | 1.006 | 0.041 / 0.767 | 0.951 (0.003) |
| `A5/A6_Spatial` | `CRD :: Spline_2D` | 0.237 (0.002) | 1.379 | 1.009 | 0.058 / 0.898 | 0.951 (0.003) |
| `A5/A6_Spatial` | `RCBD_Compact :: LMM` | 0.236 (0.002) | 1.392 | 0.996 | 0.049 / 0.922 | 0.951 (0.003) |
| `A5/A6_Spatial` | `RowCol_FSq :: OLS` | 0.235 (0.002) | 1.402 | 1.006 | 0.051 / 0.924 | 0.953 (0.003) |
| `A5/A6_Spatial` | `RepLSD_4x6x6 :: OLS` | 0.206 (0.002) | 1.832 | 1.000 | 0.055 / 0.960 | 0.948 (0.003) |
| `A5/A6_Spatial` | `CRD :: Spatial_AR1` | 0.205 (0.002) | 1.839 | 0.993 | 0.057 / 0.972 | 0.947 (0.003) |
| `A5/A6_Spatial` | `SpatialOpt :: Spatial_AR1` | 0.195 (0.002) | 2.030 | 0.993 | 0.062 / 0.977 | 0.948 (0.003) |
| `A5/A6_Spatial` | `RowCol_FSq :: Spatial_AR1` | **0.193 (0.002)** | **2.093** | **0.999** | **0.045 / 0.984** | **0.948 (0.003)** |

**Key Large-Grid Insights:**
1. **Design $\times$ Model Synergy:** Combining balanced two-way blocking (`RowCol_FSq`) with spatial REML (`gls_ar1xar1`) delivers the highest efficiency ($\text{RE} = 2.093$) and power ($0.984$) under spatial autocorrelation while preserving exact Type I error ($0.045$).
2. **Sub-Grid Blocking Advantage:** Under moderate-to-strong local $\text{AR}(1) \otimes \text{AR}(1)$ correlation, `RepLSD_4x6x6 :: OLS` ($\text{RE} = 1.832$, Power $= 0.960$) outperforms `RowCol_FSq :: OLS` ($\text{RE} = 1.402$, Power $= 0.924$) because localized $6 \times 6$ squares remove shorter-range spatial correlation than 12-plot field-wide rows/columns.
3. **Blocking Orientation Impact:** Misaligning RCBD blocks parallel to the dominant gradient (`RCBD_Col`) drops power from $0.715$ (`RCBD_Row`) to $0.519$.

---

## 6. Empirical Results — Suite C (Robustness Under Missingness, Heavy Tails, Anisotropy & Nonstationarity)

Across $M = 1{,}000$ iterations per stress scenario on the $12 \times 12$ grid ($N = 144, r = 24$, $\text{estimable\_rate} = 1.000$ across all runs):

| Scenario | Strategy | RMSE (MCSE) | RE vs CRD | ModSE/EmpSE | Power (MCSE) | 95% CI Cov (MCSE) |
|---|---|---|---|---|---|---|
| `C1_Miss15_MCAR` | `CRD :: OLS` | 0.437 (0.004) | 1.000 | 1.001 | 0.382 (0.015) | 0.953 (0.003) |
| `C1_Miss15_MCAR` | `CRD :: Spline_2D` | 0.275 (0.003) | 2.534 | 0.991 | 0.786 (0.013) | 0.947 (0.003) |
| `C1_Miss15_MCAR` | `RCBD_Compact :: LMM` | 0.267 (0.003) | 2.678 | 1.019 | 0.765 (0.013) | 0.953 (0.003) |
| `C1_Miss15_MCAR` | `RepLSD_4x6x6 :: OLS` | 0.244 (0.002) | 3.208 | 1.006 | 0.862 (0.011) | 0.952 (0.003) |
| `C1_Miss15_MCAR` | `RowCol_FSq :: OLS` | 0.274 (0.003) | 2.544 | 0.992 | 0.799 (0.013) | 0.947 (0.003) |
| `C1_Miss15_MCAR` | `RowCol_FSq :: Spatial_AR1` | **0.230 (0.002)** | **3.621** | 0.990 | **0.928 (0.008)** | 0.947 (0.003) |
| `C2_Miss15_MAR_Spatial` | `CRD :: OLS` | 0.429 (0.004) | 1.000 | 1.024 | 0.358 (0.015) | 0.952 (0.003) |
| `C2_Miss15_MAR_Spatial` | `CRD :: Spline_2D` | 0.276 (0.003) | 2.428 | 0.988 | 0.792 (0.013) | 0.945 (0.003) |
| `C2_Miss15_MAR_Spatial` | `RCBD_Compact :: LMM` | 0.269 (0.003) | 2.556 | 1.014 | 0.759 (0.014) | 0.953 (0.003) |
| `C2_Miss15_MAR_Spatial` | `RepLSD_4x6x6 :: OLS` | 0.246 (0.002) | 3.041 | 0.998 | 0.861 (0.011) | 0.949 (0.003) |
| `C2_Miss15_MAR_Spatial` | `RowCol_FSq :: Spatial_AR1` | **0.225 (0.002)** | **3.646** | 1.009 | **0.941 (0.007)** | **0.951 (0.003)** |
| `C3_HeavyTail_Aniso` | `CRD :: OLS` | 0.272 (0.003) | 1.000 | 1.007 | 0.802 (0.013) | 0.949 (0.003) |
| `C3_HeavyTail_Aniso` | `CRD :: Spline_2D` | 0.234 (0.003) | 1.351 | 1.008 | 0.899 (0.010) | 0.954 (0.003) |
| `C3_HeavyTail_Aniso` | `RCBD_Compact :: OLS` | 0.231 (0.003) | 1.387 | 0.994 | **0.923 (0.008)** | 0.947 (0.003) |
| `C3_HeavyTail_Aniso` | `RCBD_Compact :: LMM` | **0.230 (0.003)** | **1.394** | 0.996 | 0.905 (0.009) | **0.950 (0.003)** |
| `C3_HeavyTail_Aniso` | `RepLSD_4x6x6 :: OLS` | 0.247 (0.003) | 1.213 | 0.993 | 0.876 (0.010) | 0.948 (0.003) |
| `C3_HeavyTail_Aniso` | `RowCol_FSq :: OLS` | 0.260 (0.003) | 1.089 | 0.999 | 0.836 (0.012) | 0.951 (0.003) |
| `C3_HeavyTail_Aniso` | `RowCol_FSq :: Spatial_AR1` | 0.231 (0.002) | 1.376 | 0.989 | **0.924 (0.008)** | 0.945 (0.003) |
| `C4_Nonstationary_Het` | `CRD :: OLS` | 0.325 (0.004) | 1.000 | 0.989 | 0.648 (0.015) | 0.949 (0.003) |
| `C4_Nonstationary_Het` | `CRD :: Spline_2D` | 0.234 (0.002) | 1.918 | 0.993 | 0.908 (0.009) | 0.944 (0.003) |
| `C4_Nonstationary_Het` | `RCBD_Compact :: LMM` | 0.232 (0.002) | 1.967 | 1.014 | 0.902 (0.009) | 0.953 (0.003) |
| `C4_Nonstationary_Het` | `RepLSD_4x6x6 :: OLS` | 0.231 (0.002) | 1.974 | 0.994 | 0.898 (0.010) | 0.949 (0.003) |
| `C4_Nonstationary_Het` | `RowCol_FSq :: OLS` | 0.261 (0.003) | 1.547 | 0.996 | 0.819 (0.012) | 0.951 (0.003) |
| `C4_Nonstationary_Het` | `RowCol_FSq :: Spatial_AR1` | **0.212 (0.002)** | **2.351** | **1.003** | **0.955 (0.007)** | **0.952 (0.003)** |

### Key Robustness Insights
1. **Covariance Misspecification (`C3_HeavyTail_Aniso`):** Under $45^\circ$ diagonal geometric anisotropy and heavy-tailed $t_4$ errors, compact $2 \times 3$ RCBD blocks (`RCBD_Compact :: LMM`, $\text{RE} = 1.394$; `RCBD_Compact :: OLS`, $\text{RE} = 1.387$) equal or surpass `RowCol_FSq :: Spatial_AR1` ($\text{RE} = 1.376$) and strongly beat `RowCol_FSq :: OLS` ($\text{RE} = 1.089$), demonstrating that compact local blocking protects against non-axial spatial anisotropy where separable row-column structures lose efficiency.
2. **Spatial Pocket Missingness (`C1` vs `C2`):** Under 15% clustered spatial plot failure (`MAR_spatial`), Type III marginal models and spatial REML maintain nominal coverage ($\approx 0.947$–$0.953$), and `RowCol_FSq :: Spatial_AR1` recovers information across remaining neighbors to achieve $3.646\times$ relative efficiency and $0.941$ power.
3. **Nonstationary Heteroscedasticity (`C4`):** Even when the true field has spatially varying anisotropy tensors, heteroscedastic variance, and a localized fertility hotspot, `RowCol_FSq :: Spatial_AR1` improves power from $0.648$ (`CRD :: OLS`) to $0.955$ ($\text{RE} = 2.351$) while keeping SE calibration intact ($\text{ModSE}/\text{EmpSE} = 1.003$, coverage $= 0.952$).

---

## 7. Discussion, Practical Recommendations & Reproducibility

1. **Do Not Rely on Spatial Adjustment on Small Grids Without Design Protection:** For small trials ($N \approx 36$), orthogonal blocking (`Latin Square` or `Row-Column`) with classical randomization-consistent models preserves exact Type I error ($\approx 0.05$) whereas multi-parameter spatial REML (`gls_ar1xar1`) suffers SE optimism and Type I error inflation ($0.089$–$0.129$).
2. **Exploit Design $\times$ Model Synergy at Larger Sample Sizes:** At $N = 144$, combining orthogonal row-column randomization (`RowCol_FSq`) with spatial REML (`gls_ar1xar1`) consistently yields the strongest precision and calibrated inference across homogeneous, gradient, spatial, missing-plot, and nonstationary fields.
3. **Use Compact Sub-Grid Blocking Against Unknown or Diagonal Anisotropy:** When gradient direction is uncertain or diagonal anisotropy exists, compact $2\times 3$ RCBD blocks or replicated $6\times 6$ sub-squares outperform strip blocks and field-wide row-column OLS.
4. **Full Reproducibility:** Every simulation figure (`figures/suite*.svg`), summary table (`results/suite*_summary.csv`), and curated dataset (`data/*.rda`) is deterministically reproducible via `scripts/run_benchmark_study.R`, `scripts/generate_figures.R`, and `data-raw/prepare_datasets.R`.

---

## References

- Butler, D. G., Smith, A. B., & Cullis, B. R. (2014). On the design of field experiments with correlated treatment effects. *Journal of Agricultural, Biological, and Environmental Statistics*, 19(4), 539–555.
- Cochran, W. G., & Cox, G. M. (1957). *Experimental Designs* (2nd ed.). John Wiley & Sons.
- Gilmour, A. R., Cullis, B. R., & Verbyla, A. P. (1997). Accounting for natural and extraneous variation in the analysis of field experiments. *Journal of Agricultural, Biological, and Environmental Statistics*, 2(3), 269–293.
- Jacobson, M. T., & Matthews, P. (1996). Generating uniformly distributed random Latin squares. *Journal of Combinatorial Designs*, 4(6), 405–437.
- Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects from restricted maximum likelihood. *Biometrics*, 53(3), 983–997.
- Martin, R. J. (1986). On the design of experiments under spatial correlation. *Biometrika*, 73(2), 247–277.
- Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine*, 38(11), 2074–2102.
- Paciorek, C. J., & Schervish, M. J. (2006). Spatial modelling using a new class of nonstationary covariance functions. *Environmetrics*, 17(5), 483–506.
- Patterson, H. D., & Williams, E. R. (1976). A new class of resolvable incomplete block designs. *Biometrika*, 63(1), 83–92.
- Rodríguez-Álvarez, M. X., Boer, M. P., van Eeuwijk, F. A., & Eilers, P. H. C. (2018). Correcting for spatial heterogeneity in plant breeding experiments with P-splines. *Spatial Statistics*, 23, 52–71.
- Werner, C. R., Gemenet, D. C., & Tolhurst, D. J. (2024). FieldSimR: an R package for simulating plot data in multi-environment field trials. *Frontiers in Plant Science*, 15, 1330574.
