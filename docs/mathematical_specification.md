# AgriDesignBench — Milestone 1: Critical Statistical Review, Mathematical Specification, and Validation Matrix

> [!IMPORTANT]
> **Milestone Gate Notice:** Per project governance, this document completes **Milestone 1** prior to writing package implementation code. All mathematical specifications, feasibility constraints, Section 9 benchmark corrections, and validation acceptance criteria below should be reviewed and approved before initiating **Milestone 2** (field & classical design generators).

---

## 1. Architectural Separation of Concerns

`AgriDesignBench` strictly enforces Fisher's separation between **physical design**, **randomization**, **nature (field DGP)**, **statistical estimation**, and **Monte Carlo evaluation** across six decoupled stages:

$$\text{Geometry } \mathcal{G} \;\longrightarrow\; \text{Design Structure } \mathcal{D}_0 \;\xrightarrow{\;\pi \in \Pi(\mathcal{D}_0)\;}\; \text{Randomized Layout } \mathcal{D} \;\xrightarrow{\;+\text{Field } (\boldsymbol{\mu}_{\text{trend}}, \Sigma, \mathcal{M})\;}\; \text{Trial Data } \mathbf{Y} \;\xrightarrow{\;\text{Model } \mathcal{A}\;}\; \hat{\boldsymbol{\theta}}, \widehat{\text{Var}}(\hat{\boldsymbol{\theta}}) \;\longrightarrow\; \text{Benchmark Metrics}$$

Crucially:
- **Design efficiency** (e.g., A-/D-optimality of the reduced treatment information matrix $C_{\text{trt}}$ under an idealized variance structure) is never conflated with **model-fitting efficiency** or **inference calibration** (coverage, Type I error, convergence stability under misspecification).
- **Randomization distribution** ($\pi \sim \text{Uniform}(\Pi)$) is separated from **model error distribution** ($\boldsymbol{\varepsilon} \sim F(\mathbf{0}, \Sigma)$), allowing both randomization-integrated (unconditional pre-planting) and fixed-layout (conditional post-randomization) evaluations.

---

## 2. Critical Statistical Review (Pre-Implementation Audit)

Acting as an independent statistical reviewer of the project proposal reveals **ten critical mathematical traps, infeasible combinations, and potential bias sources** that must be resolved before writing code.

### 2.1 The Section 9 Benchmarking Paradox: $t = 6$ on a $12 \times 12$ Grid ($N = 144$)
Section 9 proposes comparing CRD, RCBD, Latin Square, and Row-Column allocation with **$t = 6$ treatments** on a **$12 \times 12$ grid ($N = 144$, $r = 24$)**.
- **Infeasibility of a Single Latin Square:** By definition, a Latin square of order $t$ has dimension $t \times t$. A $12 \times 12$ grid cannot hold a single $6 \times 6$ Latin square. Comparing a single $6 \times 6$ Latin square ($N=36, r=6$) against a $12 \times 12$ CRD/RCBD ($N=144, r=24$) violates equal-resource benchmarking.
- **Three Distinct Designs on $12 \times 12$ with $t = 6$:**
  1. **Replicated Latin Squares ($4 \times (6 \times 6)$):** Tiling the $12 \times 12$ field with a $2 \times 2$ array of independent $6 \times 6$ Latin squares ($r = 24$). Its blocking structure includes `square` (3 df), `row:square` (20 df), and `col:square` (20 df)—or global `row` (11 df) + `col` (11 df) depending on model assumptions.
  2. **Balanced Row-Column F-Square $F(12; 2^6)$:** A $12 \times 12$ grid where every treatment appears $12/6 = 2$ times in every row and $2$ times in every column ($N = 144, r = 24$). This is a **Row-Column / Frequency Square design**, *not* a Latin square.
  3. **RCBD Geometry Ambiguity:** On $12 \times 12$ with $t = 6$, an RCBD requires $b = 24$ blocks of size $k = 6$. Block shape matters enormously: horizontal $1 \times 6$ strips (2 blocks per row), vertical $6 \times 1$ strips (2 blocks per column), or compact $2 \times 3$ / $3 \times 2$ rectangles. Using 12 full-row blocks of size 12 creates a *generalized complete block design* ($p = 2$ replicates/block), not a standard RCBD.
- **Resolution:** Run **two complementary benchmarks** in Milestone 7:
  - **Study A (Equal Resource $12 \times 12$, $N=144, r=24, t=6$):** CRD vs. RCBD (row-strip $1\times 6$, col-strip $6\times 1$, compact $2\times 3$) vs. Replicated Latin Squares ($4 \times (6\times 6)$) vs. Balanced Row-Column F-square ($12\times 12$) vs. Spatially Optimized.
  - **Study B (Native Single Latin Square $6 \times 6$, $N=36, r=6, t=6$):** CRD vs. RCBD ($1\times 6$, $6\times 1$, $2\times 3$) vs. Single $6\times 6$ Latin Square vs. $6\times 6$ Row-Column.

### 2.2 Latin Square Randomization Completeness (Isotopy-Class Bias)
Permuting rows, columns, and treatment symbols of a *single* fixed $t \times t$ Latin square only samples its **isotopy class**. For $t = 4$, there are 2 isotopy classes; for $t = 6$, there are 22 isotopy classes ($812,851,200$ total squares). Sampling from only one class restricts the pairwise second-order inclusion probabilities of treatment pairs.
- **Resolution:** Implement Jacobson & Matthews (1996) ergodic Markov chain switching (after sufficient burn-in, e.g., $\ge 10 t^3$ moves) OR uniform sampling across complete standard-square enumerations for $t \le 5$ combined with random row, column, and treatment permutations.

### 2.3 BIBD Necessary vs. Sufficient Existence Conditions
Satisfying $vr = bk$ and $\lambda(v-1) = r(k-1)$ with $b \ge v$ does **not** guarantee a BIBD exists (e.g., Bruck–Ryser–Chowla obstructions for symmetric designs; or $v=6, k=4, b=10$ failing integrality; or $v=15, k=5, \lambda=2$ non-existence). Furthermore, generating blocks heuristically without exact incidence verification $N N^T = (r - \lambda)I_v + \lambda J_v$ produces a *partially balanced* or irregular design mislabeled as a BIBD.
- **Resolution:** Enforce all 5 algebraic necessary conditions + Bruck–Ryser–Chowla check (for $v=b$), construct only from mathematically verified families (unreduced $\binom{v}{k}$, cyclic/difference-set families, affine/projective geometries, or exact backtracking solver for small parameters), and **strictly verify** $N N^T = (r-\lambda)I_v + \lambda J_v$ before returning any BIBD object.

### 2.4 Alpha-Lattice Factorability and $\alpha(0,1)$ vs. $\alpha(0,1,2)$ Concurrence
Standard balanced-block $\alpha$-designs require $v = s \cdot k$ ($s \ge 2, k \ge 2$). Prime $v$ cannot admit equal-size incomplete blocks without unequal block sizes ($k, k-1$). Moreover, for $v=6, s=2, k=3$ with $r=3$ replicates, the pigeonhole principle forces concurrences $\lambda_{ij} \in \{0, 1, 2\}$, so no $\alpha(0,1)$-design exists—only $\alpha(0,1,2)$.
- **Resolution:** Validate $v = s \cdot k$, generate valid cyclic generating arrays $\mathbf{A}$, explicitly measure concurrence range $\{\min \lambda_{ij}, \max \lambda_{ij}\}$, distinguish $\alpha(0,1)$ ($\max \lambda_{ij} - \min \lambda_{ij} \le 1$) from $\alpha(0,1,2)$, and enforce **contiguous spatial mapping** of blocks within replicates on the $R \times C$ grid (never wrapping blocks across row boundaries).

### 2.5 Row-Column Connectedness and Rank Deficiency
Arbitrary $(t, R, C)$ row-column allocations can be **disconnected** (creating disjoint bipartite components in the treatment–row–column incidence graph), rendering some contrasts $\tau_a - \tau_b$ non-estimable even though $r_k > 0$ for every treatment.
- **Resolution:** Every Row-Column and Incomplete Block generator must compute the reduced treatment information matrix $C_{\text{trt}}$ and assert $\text{rank}(C_{\text{trt}}) = t - 1$ ($\lambda_2(C_{\text{trt}}) > 10^{-8}$) prior to returning a design.

### 2.6 Spatial Optimization Destroying Fisher Randomization Validity
A single deterministically A-optimal layout under an assumed spatial model $\Sigma_0$ has a degenerate randomization support (only $t!$ symbol permutations, leaving spatial plot partitions rigid). Under covariance misspecification or an unmodeled deterministic gradient, single-optimum designs can suffer **conditional bias** and invalid permutation p-values.
- **Resolution:** Support two explicitly tagged modes:
  1. `mode = "optimal_deterministic"` (pure model-based benchmark baseline, flagged as non-randomized beyond symbol labels), and
  2. `mode = "randomization_safeguarded"` ($\epsilon$-optimal randomized search drawing uniformly/stochastically from layouts within $(1-\epsilon)$ of optimal A-efficiency across random restarts + grid symmetry group transformations + treatment-label permutations, reporting design support entropy).

### 2.7 `nlme::corAR1()` Misuse for 2D Spatial Grids
A classic R programming bug is passing `corAR1(form = ~ col | row)` expecting a 2D field correlation. In `nlme`, `corAR1` grouped by `row` models **1D correlation along columns within each row and zero correlation between rows**. `nlme` does *not* provide a built-in separable Kronecker `AR(1) x AR(1)` correlation structure.
- **Resolution:** Implement an exact custom/profiled Kronecker separable AR(1) $\otimes$ AR(1) (+ nugget) REML estimator (and/or validated custom `corKronAR1` `corStruct` tested against exact analytical GLS matrix algebra) rather than misapplying 1D `nlme::corAR1()`.

### 2.8 Stationary Marginal Variance vs. Innovation Variance in AR(1)
Simulating $e_t = \rho e_{t-1} + \eta_t$ with $\text{Var}(\eta_t) = \sigma^2$ causes marginal plot variance to grow as $\sigma^2 / (1-\rho^2)$, confounding correlation strength $\rho$ with noise magnitude. Similarly, Gaussian covariance kernels become severely ill-conditioned ($\kappa(\Sigma) > 10^{12}$) at moderate ranges $\phi$, causing silent Cholesky breakdown or artificial `nearPD` distortion.
- **Resolution:** Parameterize every stationary spatial covariance strictly via a **unit-diagonal correlation matrix** $\Sigma = \sigma_s^2 R(\theta) + \sigma_0^2 I_N$ with $\sigma^2 = \sigma_s^2 + \sigma_0^2$. Explicitly enforce nugget regularization thresholds / condition-number diagnostics $\kappa(\Sigma)$, and **never silently modify $\Sigma$** without recording and warning.

### 2.9 Unconditional vs. Conditional Monte Carlo Evaluation & Common Random Numbers
Fixing a single layout $D_0$ across 1,000 error draws measures **conditional bias of that realization** (where an unlucky CRD looks biased!). Conversely, re-randomizing independently with unrelated error streams increases Monte Carlo variance across design comparisons.
- **Resolution:** Primary benchmarks evaluate **unconditional pre-planting performance**: each iteration $m$ draws a fresh design randomization $D_d^{(m)}$ from design stream $S_{\text{des},d}^{(m)}$ while evaluating all competing designs on a **Common Random Numbers (CRN)** field realization $F^{(m)} = f^{(m)} + \varepsilon^{(m)}$ from field stream $S_{\text{field}}^{(m)}$ (using L'Ecuyer-CMRG sub-streams for exact sequential/parallel bitwise reproducibility).

### 2.10 Small-Sample Spatial GLS Type I Error Inflation & Unbalanced Type I Sums of Squares
- Using `stats::aov()` (Type I sequential SS) when missing plots break orthogonality yields order-dependent sums of squares and biased F-tests. All fixed linear models must use **marginal (Type III) contrast tests** via `stats::lm()` + estimable contrast matrix $\mathbf{K}$.
- Asymptotic Wald tests on spatial GLS/LMMs (`gls`, `lme`, `gam`) ignore variance-parameter estimation uncertainty and inflate Type I error on small grids ($N = 36$). We must implement **Kenward–Roger (1997)** / **Satterthwaite** adjusted $F$-tests and $t$-intervals where mathematically defined, and empirically quantify any unadjusted Type I error distortion.
- **R 4.5.1 Local Environment Audit:** Local inspection confirmed base + recommended packages are installed (`stats`, `nlme`, `Matrix`, `MASS`, `mgcv`, `parallel`, `splines`, `tools`, `utils`, `methods`), whereas `lme4`, `glmmTMB`, `SpATS`, `emmeans`, `pbkrtest`, `testthat`, `roxygen2`, `devtools`, `lintr` are not yet installed. Therefore, core `Imports` should depend strictly on guaranteed base/recommended R (`stats`, `nlme`, `Matrix`, `mgcv`, `parallel`, `methods`, `utils`), with pure-R/Matrix REML solvers for crossed random effects and Kronecker AR(1) $\otimes$ AR(1), while `lme4`, `glmmTMB`, `SpATS`, `emmeans`, `pbkrtest`, `testthat`, `roxygen2`, `lintr` reside in `Suggests` with clean adapters (and `testthat`/`roxygen2` installation evaluated for Milestone 2+).

---

## 3. Field Geometry & Coordinate Specification (`field_generation.R`)

Consider a discrete field layout consisting of $N \le R \cdot C$ active plots embedded in an $R \times C$ rectangular lattice ($R, C \in \mathbb{Z}_{\ge 1}$):
- Grid index for plot $p \in \{1, \dots, N\}$: row $r_p \in \{1, \dots, R\}$, column $c_p \in \{1, \dots, C\}$.
- Physical plot dimensions: plot length $\Delta_r > 0$ (row pitch) and plot width $\Delta_c > 0$ (column pitch), with physical centroid coordinates:
  $$x_p = (r_p - 0.5)\Delta_r, \qquad y_p = (c_p - 0.5)\Delta_c$$
  (Square plots correspond to $\Delta_r = \Delta_c = 1$; rectangular agronomic plots, e.g., $6\,\text{m} \times 1.5\,\text{m}$, correspond to $\Delta_r = 6, \Delta_c = 1.5$, directly affecting Euclidean distances $d_{ab}$ under isotropic/anisotropic covariances!).
- Active mask $\mathcal{G} \subseteq \{1,\dots,R\} \times \{1,\dots,C\}$ supports regular rectangular grids ($\mathcal{G} = \{1,\dots,R\} \times \{1,\dots,C\}$, $N = R C$) as well as irregular/L-shaped or obstructed field geometries ($N < RC$).
- Spatial neighborhood graph: Rook adjacency ($|r_a - r_b| + |c_a - c_b| = 1$) and Queen adjacency ($\max(|r_a - r_b|, |c_a - c_b|) = 1$), used for Moran's $I$ diagnostics and neighbor-balanced spatial designs.

---

## 4. Experimental Design Generators & Randomization Theory

For any design with $t \ge 2$ treatments, $N$ plots, and replication vector $\mathbf{r} = (r_1, \dots, r_t)^T$ ($\sum_{k=1}^t r_k = N$):
- Let $X_\tau \in \{0,1\}^{N \times t}$ be the treatment incidence matrix ($X_\tau^T X_\tau = \text{diag}(\mathbf{r})$) and $X_0 \in \mathbb{R}^{N \times p_0}$ be the design's nuisance/blocking design matrix (e.g., $\mathbf{1}_N$ for CRD; $[\mathbf{1}, Z_B]$ for RCBD/BIBD; $[\mathbf{1}, Z_R, Z_C]$ for LSD/Row-Column; $[\mathbf{1}, Z_{\text{rep}}, Z_{\text{blk:rep}}]$ for Alpha-lattice).
- The **reduced fixed-effects treatment information matrix** is:
  $$C_{\text{trt}} = X_\tau^T \left(I_N - X_0 (X_0^T X_0)^- X_0^T\right) X_\tau$$
  Note: $C_{\text{trt}} \mathbf{1}_t = \mathbf{0}$, so $\text{rank}(C_{\text{trt}}) \le t - 1$.
  - **Connectedness condition:** $\text{rank}(C_{\text{trt}}) = t - 1 \iff \lambda_2(C_{\text{trt}}) > 0$ (where $0 = \lambda_1 \le \lambda_2 \le \dots \le \lambda_t$).
  - **Design A-efficiency** (for equireplicated $r$ relative to orthogonal design with $C_{\text{orth}} = r(I_t - \frac{1}{t}J_t)$):
    $$E_A = \frac{t - 1}{r \sum_{k=2}^t \lambda_k^{-1}} \in (0, 1]$$
  - **Design D-efficiency:**
    $$E_D = \frac{1}{r} \left(\prod_{k=2}^t \lambda_k\right)^{1/(t-1)} \in (0, 1]$$

### 4.1 Completely Randomized Design (CRD) — `design_crd.R`
- **Constraints:** $t \ge 2$, $\sum_{k=1}^t r_k = N$, $r_k \ge 1$ (for variance estimation without pure replication failure, require $N > t$; equal replication $r_k = N/t$ when $t \mid N$).
- **Information matrix:** $C_{\text{trt}} = \text{diag}(\mathbf{r}) - \frac{1}{N} \mathbf{r}\mathbf{r}^T$; if equal $r$, $E_A = E_D = 1$.
- **Randomization:** Uniform permutation $\pi \sim \text{Uniform}(S_N)$ applied to the treatment multiset over active plots $\mathcal{G}$ (Fisher–Yates / `sample.int(N)`). Support size: $\frac{N!}{\prod_{k=1}^t r_k!}$.

### 4.2 Randomized Complete Block Design (RCBD) — `design_rcbd.R`
- **Constraints:** $b \ge 2$ contiguous blocks of size $k = t$ ($N = b \cdot t$). Block geometry $(b_r, b_c)$ must satisfy $b_r \cdot b_c = t$, $b_r \mid R$, and $b_c \mid C$ on a rectangular $R \times C$ lattice (if $b_r, b_c$ unspecified, default to explicit choice or error if non-tileable—never wrap blocks silently!).
- **Information matrix:** $C_{\text{trt}} = b\left(I_t - \frac{1}{t}J_t\right)$, $E_A = E_D = 1$.
- **Randomization:** Independent uniform permutation $\pi_j \sim \text{Uniform}(S_t)$ within each block $j = 1, \dots, b$. Support size: $(t!)^b$.

### 4.3 Latin Square Design (LSD) — `design_latin_square.R`
- **Constraints:**
  - **Single Latin Square:** Strictly $R = C = t \ge 2$, $N = t^2$, $r = t$. Each treatment appears exactly once in every row and every column: $N_{\text{row}} = J_t$, $N_{\text{col}} = J_t$.
  - **Replicated Latin Squares (Explicit Extension):** $R = m_r t$, $C = m_c t$ ($m_r, m_c \ge 1$, $m_r m_c = m \ge 1$ squares), partitioning the grid into $m$ contiguous $t \times t$ Latin squares ($N = m t^2, r = mt$). Explicitly tagged as `replicated_latin_square`, keeping `square`, `row_in_square`, `col_in_square`, `global_row`, and `global_col` distinct.
- **Information matrix (single square):** $C_{\text{trt}} = t\left(I_t - \frac{1}{t}J_t\right)$, $E_A = E_D = 1$, residual $df = (t-1)(t-2)$ (so $t \ge 3$ is required for positive error $df$ in single-square classical ANOVA!).
- **Randomization:**
  - For $t \le 3$: exact enumeration + uniform draw.
  - For $t \ge 4$: Jacobson & Matthews (1996) Markov chain on $t \times t$ Latin squares (burn-in $\ge 20 t^3$ valid steps ensuring an actual Latin square state), followed by independent uniform permutations of rows, columns, and treatment symbols within each square (ensuring sampling across *all* isotopy classes, not a single fixed square!).

### 4.4 Row-Column Design (RCD) — `design_row_column.R`
Distinguished strictly from Latin Squares: $R, C, t$ need not satisfy $R = C = t$.
- **Feasible Regimes:**
  1. **Balanced F-Square ($t \mid R$ and $t \mid C$):** $R = a t$, $C = b t$ ($a, b \ge 1$ not both 1, or $a=b=2$ for $12\times 12, t=6$): every treatment occurs $C/t$ times in each row and $R/t$ times in each column ($E_A = E_D = 1$, orthogonal to global row and column factors!).
  2. **Youden / Generalized Row-Column ($R < t$ or $C < t$, or non-divisible $R, C$):** Target near-equal replication $r_k \in \{\lfloor N/t \rfloor, \lceil N/t \rceil\}$, near-equal row concurrences ($N_{\text{row}, ik} \in \{\lfloor C/t \rfloor, \lceil C/t \rceil\}$) and column concurrences ($N_{\text{col}, jk} \in \{\lfloor R/t \rfloor, \lceil R/t \rceil\}$).
- **Construction & Validation:**
  - When $t \mid R$ and $t \mid C$, construct exact F-square directly via cyclic/Kronecker shifts of an orthogonal Latin square base + pairwise interchange randomization; verify $N_{\text{row}} = \frac{C}{t} J_{R \times t}$ and $N_{\text{col}} = \frac{R}{t} J_{C \times t}$.
  - For general incomplete $(t, R, C)$, optimize $E_A$ (or trace of $C_{\text{trt}}^+$) via coordinate/pairwise exchange over valid row-balanced/column-balanced candidates, assert connectedness $\text{rank}(C_{\text{trt}}) = t - 1$ (rejecting infeasible specs such as $R=1$ or $N \le R + C + t - 2$ where residual $df \le 0$!), then apply independent uniform permutations of all $R$ rows, all $C$ columns, and all $t$ treatment labels.

### 4.5 Balanced Incomplete Block Design (BIBD) — `design_bibd.R`
- **Parameters & Mandatory Necessary Conditions:** $(v, b, r, k, \lambda)$ with $2 \le k < v$:
  1. $v r = b k = N$ (integer)
  2. $\lambda (v - 1) = r (k - 1)$ with $\lambda \in \mathbb{Z}_{\ge 1}$
  3. Fisher's inequality: $b \ge v$ (equivalently $r \ge k$)
  4. Symmetric BIBD ($v = b$, $k = r$): Bruck–Ryser–Chowla (BRC) theorem: if $v$ is even, $k - \lambda$ must be a perfect square; if $v$ is odd, $z^2 = (k-\lambda)x^2 + (-1)^{(v-1)/2}\lambda y^2$ must admit a non-zero integer solution $(x, y, z)$.
  5. Unreduced bound: if $b = \binom{v}{k}$ (or multiple thereof), exact construction always exists.
- **Exact Algebraic Verification:** Incidence matrix $N_{\text{inc}} \in \{0,1\}^{v \times b}$ must satisfy:
  $$N_{\text{inc}} \mathbf{1}_b = r \mathbf{1}_v, \qquad N_{\text{inc}}^T \mathbf{1}_v = k \mathbf{1}_b, \qquad N_{\text{inc}} N_{\text{inc}}^T = (r - \lambda)I_v + \lambda J_v$$
  Design efficiency factor is analytically known: $E_A = \frac{\lambda v}{r k} = \frac{v(k-1)}{k(v-1)} < 1$, and $C_{\text{trt}} = \frac{\lambda v}{k}\left(I_v - \frac{1}{v}J_v\right)$.
- **Construction Strategy:** Exact catalog / finite-field difference sets / unreduced $\binom{v}{k}$ / deterministic backtracking search for small parameters, throwing an explicit `"InfeasibleBIBDError"` whenever parameters fail algebraic conditions or no exact incidence matrix satisfies $N_{\text{inc}} N_{\text{inc}}^T = (r-\lambda)I_v + \lambda J_v$.
- **Randomization & Spatial Embedding:** Permute block order uniformly ($S_b$), plot positions within each block independently ($S_k^b$), and treatment labels uniformly ($S_v$); optionally embed blocks into contiguous $(b_r \times b_c = k)$ grid tiles when a rectangular field is provided.

### 4.6 Alpha-Lattice Design — `design_alpha_lattice.R`
- **Parameters & Constraints:** $v = s \cdot k$ treatments ($s \ge 2$ blocks/replicate, block size $k \ge 2$), $r \ge 2$ complete replicates ($b = r \cdot s$ blocks, $N = r \cdot v$).
- **Algorithm (Patterson & Williams, 1976):**
  Construct a $k \times r$ generating array $\mathbf{A} = [a_{j,p}]$ with entries in $\{0, \dots, s-1\}$. Treatment $i = j \cdot s + u$ ($j \in \{0,\dots,k-1\}, u \in \{0,\dots,s-1\}$) in replicate $p \in \{1,\dots,r\}$ is assigned to incomplete block $(u + a_{j,p}) \bmod s$.
  - Select $\mathbf{A}$ minimizing concurrence variance $\text{Var}(\lambda_{ii'})$ (specifically achieving $\alpha(0,1)$ whenever $r \le s$ and distinct differences mod $s$ exist, e.g. $a_{j,p} = (j-1)(p-1) \bmod s$ for prime $s$ with $r \le s$ and $k \le s$, or optimal search over $\mathbb{Z}_s^{k \times r}$ maximizing $E_A$).
  - Verify resolvability (every replicate contains $1,\dots,v$ once), block size $k$, connectedness $\text{rank}(C_{\text{trt}}) = v - 1$, and report exact concurrence spectrum $\{\lambda_{ii'}\}$ ($\alpha(0,1)$ vs $\alpha(0,1,2)$) and canonical efficiency factor $E_A$.
- **Randomization & Spatial Embedding:** Independent permutation of replicates (or fixed spatial blocks), independent permutation of blocks within each replicate, independent permutation of plots within each block, and uniform permutation of treatment labels $1 \dots v$. Map each replicate to a contiguous $R_{\text{rep}} \times C_{\text{rep}}$ sub-grid and each block to a contiguous $b_r \times b_c = k$ tile inside it.

### 4.7 Spatially Optimized Treatment Allocation — `spatial_optimization.R`
- **Objective Function:** Given working spatial correlation matrix $R_0(\theta)$ (e.g., separable $\text{AR}(1)(\rho_r) \otimes \text{AR}(1)(\rho_c) + \psi I_N$ or exponential kernel) and nuisance fixed-effect matrix $X_0$ (intercept $\mathbf{1}_N$, or optional row/col/rep fixed terms), define $V_0 = (1 - \psi) R_0(\theta) + \psi I_N$ and generalized treatment information matrix:
  $$C_{\text{GLS}}(D) = X_\tau^T V_0^{-1} X_\tau - X_\tau^T V_0^{-1} X_0 (X_0^T V_0^{-1} X_0)^- X_0^T V_0^{-1} X_\tau$$
  Minimize the **all-pairwise average GLS contrast variance** (A-optimality):
  $$\Phi_A(D; V_0) = \frac{2}{t(t-1)} \sum_{1 \le a < b \le t} (\mathbf{e}_a - \mathbf{e}_b)^T C_{\text{GLS}}(D)^+ (\mathbf{e}_a - \mathbf{e}_b) = \frac{2}{t-1} \operatorname{tr}\!\left(C_{\text{GLS}}(D)^+\right)$$
  subject to connectedness $\text{rank}(C_{\text{GLS}}(D)) = t-1$ and target replication $\mathbf{r}$ (optionally constrained within complete blocks/replicates for resolvable spatial designs).
- **Fast Rank-2 Update / Simulated Annealing Engine:** Start from a valid randomized design $D_{\text{init}}$; propose pairwise treatment swaps preserving $\mathbf{r}$ (and replicate/block membership if resolvable), using Woodbury rank-2 updates or Cholesky solves to evaluate $\Phi_A$.
- **Randomization Safeguards (`safeguard_mode`):**
  - `"deterministic"`: Single best $\Phi_A$ found across multi-start SA + uniform label permutation ($S_t$).
  - `"epsilon_pool"` (Default for randomized trials): Generate $K_{\text{cand}}$ independent SA trajectories with mild annealing temperature, retain the $\epsilon$-optimal admissible set $\mathcal{D}_\epsilon = \{D : \Phi_A(D) \le (1 + \epsilon)\Phi_A^*\}$, apply random symmetry-preserving grid flips (row reversal / column reversal; $90^\circ$ rotation if $R=C$ and isotropic), sample $D \sim \text{Uniform}(\mathcal{D}_\epsilon)$, and permute treatment labels uniformly. Report $\epsilon$, achieved $\Phi_A / \Phi_A^*$, and unique partition count / entropy.
  - `"neighbor_balanced_rcbd"` / `"resolvable_spatial"`: Constrain swaps within complete replicate strata to guarantee orthogonal replicate balance *and* spatial neighbor dispersion.

---

## 5. Field Simulation Engine Specification (`field_generation.R`, `error_generation.R`)

### 5.1 Data-Generating Process (DGP)
For plot $p \in \{1,\dots,N\}$ assigned treatment $k(p) \in \{1,\dots,t\}$ (missingness indicator $m_p \in \{0, 1\}$, observed iff $m_p = 0$):
$$Y_p = \mu + \tau_{k(p)} + f(x_p, y_p) + b_{p} + \varepsilon_p$$
where:
- $\mu \in \mathbb{R}$: overall intercept (default $\mu = 0$ or agronomic baseline e.g. $5.0\,\text{t/ha}$).
- $\boldsymbol{\tau} = (\tau_1, \dots, \tau_t)^T$: true treatment effects, constrained by $\sum_{k=1}^t \tau_k = 0$ (identifiability without loss of generality; contrasts $\tau_a - \tau_b$ invariant to shifts).
- $f(x_p, y_p)$: deterministic or random-coefficient spatial fertility trend, centered across active plots so $\frac{1}{N}\sum_{p=1}^N f(x_p, y_p) = 0$.
- $b_p$: optional random row/column or environmental stray effects (independent of $\varepsilon_p$, default $0$ unless testing random-stratum DGP).
- $\boldsymbol{\varepsilon} \sim (\mathbf{0}, \Sigma)$: $N \times 1$ random error vector.

### 5.2 Spatial Fertility Trend Library $f(x, y)$
Normalize coordinates to $[-1, 1]^2$: $\tilde{x}_p = \frac{2(r_p - 1)}{R - 1} - 1$ (0 if $R=1$), $\tilde{y}_p = \frac{2(c_p - 1)}{C - 1} - 1$ (0 if $C=1$):
1. **Homogeneous:** $f(x, y) \equiv 0$.
2. **Linear Gradient:** $f(\tilde{x}, \tilde{y}) = \beta_r \tilde{x} + \beta_c \tilde{y}$ (e.g., $\beta_r = \Delta_{\text{grad}}/2, \beta_c = 0$ gives total end-to-end fertility span $\Delta_{\text{grad}}$).
3. **Quadratic / Saddle Trend:** $f(\tilde{x}, \tilde{y}) = \beta_r \tilde{x} + \beta_c \tilde{y} + \gamma_{rr}(\tilde{x}^2 - \bar{\tilde{x}}^2) + \gamma_{cc}(\tilde{y}^2 - \bar{\tilde{y}}^2) + \gamma_{rc}\tilde{x}\tilde{y}$.
4. **Sinusoidal / Periodic Management Stripes (e.g., irrigation/tillage passes):** $f(\tilde{x}, \tilde{y}) = A \sin(\omega_r \pi \tilde{x} + \omega_c \pi \tilde{y} + \phi_0)$ (centered).
5. **Localized Patch / Hotspot Heterogeneity:** $f(x, y) = \sum_{h=1}^{H} w_h \exp\left(-\frac{(x - x_{0h})^2 + (y - y_{0h})^2}{2 s_h^2}\right)$ (centered).
6. **Step / Soil-Zone Discontinuity:** $f(\tilde{x}, \tilde{y}) = \delta_{\text{step}} (\mathbf{1}(\tilde{x} > c_0) - \bar{I})$ (e.g., previous crop residue boundary).

### 5.3 Covariance & Error Structures ($\Sigma$)
To isolate correlation structure from total variance, decompose $\Sigma$ with **spatial variance $\sigma_s^2 \ge 0$** and **nugget (independent plot/measurement) variance $\sigma_0^2 \ge 0$**, total marginal variance $\sigma^2 = \sigma_s^2 + \sigma_0^2 > 0$, nugget fraction $\psi = \sigma_0^2 / \sigma^2 \in [0, 1]$:
$$\Sigma = \sigma_s^2 R(\theta) + \sigma_0^2 I_N = \sigma^2 \big[(1 - \psi) R(\theta) + \psi I_N\big], \qquad \text{diag}(R(\theta)) = \mathbf{1}_N$$

| # | Structure Name | Correlation $R_{ab}(\theta)$ between plot $a=(r_a,c_a)$ and $b=(r_b,c_b)$ | Valid Parameter Space | Factorization & Numerical Guard |
|---|---|---|---|---|
| 1 | **Independent Gaussian** | $\delta_{ab}$ | $\sigma^2 > 0$ | $\sigma I_N$ ($O(N)$) |
| 2 | **Row-Direction AR(1)** *(along columns within each row)* | $\mathbf{1}(r_a = r_b) \, \rho_c^{|c_a - c_b|}$ | $\rho_c \in (-1, 1)$ | Exact closed-form block bidiagonal Cholesky of $R_{\text{AR1}}(C,\rho_c)$ ($O(N)$) |
| 3 | **Column-Direction AR(1)** *(along rows within each column)* | $\mathbf{1}(c_a = c_b) \, \rho_r^{|r_a - r_b|}$ | $\rho_r \in (-1, 1)$ | Exact Cholesky of $R_{\text{AR1}}(R,\rho_r)$ ($O(N)$) |
| 4 | **Separable Row-Column AR(1)** | $\rho_r^{|r_a - r_b|} \, \rho_c^{|c_a - c_b|}$ | $\rho_r, \rho_c \in (-1, 1)$ | If $\psi=0$ & regular grid: Kronecker $L = L_r \otimes L_c$ ($O(R^3+C^3+N^2)$); if $\psi > 0$ or irregular: dense/sparse Cholesky |
| 5 | **Exponential Spatial** | $\exp(-d_{ab} / \phi)$ | $\phi > 0$, distinct $(x_p, y_p)$ | Cholesky $L = \text{chol}(\Sigma)$; $\kappa(\Sigma)$ checked |
| 6 | **Gaussian Spatial** | $\exp(-(d_{ab} / \phi)^2)$ | $\phi > 0$, distinct coords; **requires nugget $\psi \ge 10^{-5}$ or verified $\kappa(\Sigma) < 10^{10}$** | Super-exponential eigenvalue decay! Warn & abort/require explicit nugget if non-PD numerically |
| 7 | **Geometric Anisotropic** | $\exp\!\big(-\big(d_{\text{aniso}}(\mathbf{s}_a, \mathbf{s}_b)\big)^\gamma\big)$, $\gamma \in \{1, 2\}$, where $d_{\text{aniso}} = \sqrt{\Delta \mathbf{s}^T Q(\theta)^T \text{diag}(\phi_1^{-2}, \phi_2^{-2}) Q(\theta) \Delta \mathbf{s}}$ | $\phi_1, \phi_2 > 0$, $\theta \in [0, \pi)$ | Guaranteed SPD for $\gamma \in \{1, 2\}$ (Bochner in transformed $\mathbb{R}^2$); $\psi$ guard for $\gamma=2$ |
| 8 | **Nonstationary Spatial (Paciorek–Schervish + Heteroscedastic)** | $\Sigma_{ab} = \sigma(\mathbf{s}_a)\sigma(\mathbf{s}_b) \cdot \big[(1-\psi) R_{\text{PS}}(\mathbf{s}_a, \mathbf{s}_b) + \psi \delta_{ab}\big]$, where $R_{\text{PS}}(\mathbf{s}_a, \mathbf{s}_b) = |\Sigma_a|^{1/4} |\Sigma_b|^{1/4} \left|\frac{\Sigma_a + \Sigma_b}{2}\right|^{-1/2} \exp(-\sqrt{Q_{ab}})$ | Smooth SPD $2\times 2$ tensor field $\Sigma(\mathbf{s}) \succ 0$, $\sigma(\mathbf{s}) > 0$ | Provably symmetric & SPD (Paciorek & Schervish, 2006); exact eigendecomposition/Cholesky verification |

**Non-Gaussian Error & Variance Heterogeneity Extensions:**
- **Heteroscedastic Plot Variances:** $D_\sigma = \text{diag}(\sigma_1, \dots, \sigma_N)$ ($\sigma_p > 0$ varying by row/col, gradient, or treatment) yielding $\Sigma_{\text{het}} = D_\sigma R_{\text{corr}} D_\sigma$, where $R_{\text{corr}} = (1-\psi) R(\theta) + \psi I_N$.
- **Non-Normal Errors:** Generate standardized i.i.d. innovations $\mathbf{z} = (z_1,\dots,z_N)^T$ with $\mathbb{E}[z_p]=0, \text{Var}(z_p)=1$ from Student-$t_\nu$ ($\nu > 2$, heavy tails; scaled by $\sqrt{(\nu-2)/\nu}$), shifted/scaled Gamma($\alpha$) (skewness $2/\sqrt{\alpha}$), or contaminated normal mixture $(1-\pi)\mathcal{N}(0,1) + \pi \mathcal{N}(0, \kappa^2)$ (rescaled to unit variance), then set $\boldsymbol{\varepsilon} = L \mathbf{z}$ where $\Sigma = L L^T$. This preserves $\mathbb{E}[\boldsymbol{\varepsilon}] = \mathbf{0}$ and $\text{Cov}(\boldsymbol{\varepsilon}) = \Sigma$ identically while testing normality robustness!
- **Mandatory Covariance Validation Rules (`validate_covariance_matrix`):** Check `isSymmetric(Sigma, tol = 1e-10)`, strictly positive diagonal, `all(eigenvalues > 1e-12 * max(eigenvalues))`, finite condition number $\kappa(\Sigma)$, and analytical parameter bounds. **Fail explicitly on invalid parameters or non-PD matrices—never apply silent `Matrix::nearPD()`.**

### 5.4 Missing Experimental Units & Crop Failure Mechanisms
Given target missing proportion $p_{\text{miss}} \in [0, 0.5)$:
1. **MCAR:** $m_p \stackrel{\text{i.i.d.}}{\sim} \text{Bernoulli}(p_{\text{miss}})$ (or exact count $\lfloor N p_{\text{miss}} \rfloor$ randomly sampled).
2. **Spatial Pocket / MAR (e.g., waterlogging/pest patch):** Draw latent smooth/hotspot field $U_p$, drop plots where $U_p$ exceeds the $(1 - p_{\text{miss}})$-quantile (or within radius $d_0$ of random failure epicenter).
3. **MNAR (Yield-Threshold Crop Failure):** Drop plots whose latent true response $Y_p^*$ falls below threshold $y_{\text{fail}}$ (calibrated to expected missing rate $p_{\text{miss}}$).
- **Post-Missingness Audit:** Always record realized $N_{\text{obs}}$, missingness vector per treatment $(r_1^{\text{obs}}, \dots, r_t^{\text{obs}})$, whether any treatment has $r_k^{\text{obs}} = 0$, and whether the observed design remains **connected** ($\text{rank}(C_{\text{trt}}^{\text{obs}}) = t - 1$).

---

## 6. Statistical Analysis Engine & Compatibility Matrix (`model_fitting.R`, `treatment_contrasts.R`, `diagnostics.R`)

### 6.1 Design $\times$ Analysis Model Compatibility Matrix
To enforce *"Do not force every design to use the same analysis model if that would violate its statistical assumptions"*:

| Design \ Analysis | `aov_crd` ($y \sim \text{trt}$) | `lm_block` ($y \sim \text{blk} + \text{trt}$) | `lm_rowcol` ($y \sim \text{row} + \text{col} + \text{trt}$) | `lmm_block` (`(1\|blk)` or `(1\|rep:blk)`) | `lmm_rowcol` (`(1\|row)+(1\|col)`) | `gls_spatial` (AR1$\otimes$AR1 / Exp + nugget) | `spline_2d` (P-spline `te(r,c)` REML) |
|---|---|---|---|---|---|---|---|
| **CRD** | **Primary (Exact)** | Invalid (no blocks) | Invalid (no RC strata) | Invalid (no blocks) | Invalid (no RC strata) | Valid model-based | Valid model-based |
| **RCBD** | Misspecified (ignores block) | **Primary (Exact)** | Misspecified unless nested | **Valid (REML)** | Invalid (no col strata) | Valid (w/ or w/o blk) | Valid (w/ or w/o blk) |
| **Latin Square (Single)** | Misspecified | Misspecified (1-way only) | **Primary (Exact)** | Misspecified | Valid (crossed RC REML) | Valid (w/ RC or spatial) | Valid (note small $N$ df!) |
| **Replicated LSD ($m \times (t\times t)$)** | Misspecified | Misspecified | **Primary (`sq+row:sq+col:sq+trt`)** | Valid (`sq + (1\|r:sq)+(1\|c:sq)`) | Valid (with `sq` fixed) | Valid (w/ `sq` fixed) | Valid (w/ `sq` fixed) |
| **Row-Column / F-Sq** | Misspecified | Misspecified | **Primary (Type III LM)** | Misspecified (1-way) | **Primary (LMM)** | Valid (w/ RC or spatial) | Valid |
| **BIBD** | Misspecified | Valid (Intrablock fixed) | Invalid | **Primary (Inter-block REML)** | Invalid | Valid (blk + spatial) | Valid |
| **Alpha-Lattice** | Misspecified | Valid (Intrablock fixed) | Invalid | **Primary (`rep + (1\|rep:blk)`)** | Invalid | Valid (`rep + blk + spatial`) | Valid (`rep + te(r,c)`) |
| **Spatial Opt** | Valid only if $\Sigma=I$ | Only if resolvable | Optional trend terms | Only if resolvable | Optional | **Primary (GLS / LMM)** | **Valid (Smooth trend)** |

*Default policy:* Calling `fit_design_model(data, model = ...)` blocks **Invalid** combinations with a clear error unless `allow_misspecified = TRUE` is explicitly passed for deliberate misspecification benchmarking (Section 2).

### 6.2 Model Specifications & Inference Equations
1. **Marginal Fixed-Effects Linear Model (`lm_fixed` via `stats::lm`, Type III):**
   $$\mathbf{y}_{\text{obs}} = X_0 \boldsymbol{\beta}_0 + X_\tau \boldsymbol{\tau} + \boldsymbol{\varepsilon}, \qquad \hat{\boldsymbol{\beta}} = (X^T X)^{-1} X^T \mathbf{y}_{\text{obs}}, \qquad \widehat{\text{Cov}}(\hat{\boldsymbol{\beta}}) = \hat{\sigma}^2 (X^T X)^{-1}$$
   Note: Under missing plots, $(X^T X)$ uses sum-to-zero (`contr.sum`) contrasts for nuisance factors and Type III contrast matrix $\mathbf{K}$ on $\hat{\boldsymbol{\tau}}$, ensuring **order-invariant** marginal treatment estimates and exact equivalence to classical ANOVA when complete!
2. **Linear Mixed-Effects Model (`lmm_reml`):**
   $$\mathbf{y}_{\text{obs}} = X \boldsymbol{\beta} + Z \mathbf{u} + \boldsymbol{\varepsilon}, \qquad \mathbf{u} \sim \mathcal{N}(\mathbf{0}, G(\boldsymbol{\gamma})), \qquad \boldsymbol{\varepsilon} \sim \mathcal{N}(\mathbf{0}, \sigma^2 I)$$
   Estimated via REML maximizing $\ell_{\text{REML}}(\boldsymbol{\gamma}, \sigma^2)$ using `nlme::lme()` for single/nested strata (`RCBD`, `BIBD`, `Alpha-lattice`) and exact profiled REML via `Matrix` (or `lme4::lmer` + `pbkrtest` when installed) for crossed random effects (`Row-Column`).
   - **Small-Sample Degrees of Freedom:** Compute **Satterthwaite** (or **Kenward–Roger** 1997 inflation $\widehat{\text{Cov}}_{\text{KR}}(\hat{\boldsymbol{\beta}})$ and $df_{\text{KR}}$) via numerical/analytical Hessian of $V(\boldsymbol{\gamma}) = Z G(\boldsymbol{\gamma}) Z^T + \sigma^2 I$ with respect to variance components $\boldsymbol{\vartheta} = (\boldsymbol{\gamma}, \sigma^2)$, avoiding naive $N - p$ Wald inflation.
   - **Boundary Singular Fits:** When $\hat{\sigma}_{\text{blk}}^2 \le 10^{-8} \hat{\sigma}^2$, record `boundary_singular = TRUE` (never crash silently; report boundary rate separately in diagnostics!).
3. **Parametric Spatial GLS / Spatial LMM (`gls_spatial`):**
   $$\mathbf{y}_{\text{obs}} = X \boldsymbol{\beta} + \boldsymbol{\varepsilon}, \qquad \boldsymbol{\varepsilon} \sim \mathcal{N}(\mathbf{0}, \Sigma(\boldsymbol{\vartheta}))$$
   where $\Sigma(\boldsymbol{\vartheta}) = \sigma^2 \big[(1 - \psi) R(\theta) + \psi I\big]$ supports:
   - Separable $\text{AR}(1)(\rho_r) \otimes \text{AR}(1)(\rho_c) + \text{nugget}\,\psi$ (Gilmour, Cullis & Verbyla, 1997) with optional fixed/random row and column effects or linear trend, estimated via exact REML optimization (over $(\text{atanh}\,\rho_r, \text{atanh}\,\rho_c, \text{logit}\,\psi)$ bounded inside $[-0.98, 0.98]^2 \times [10^{-4}, 1 - 10^{-4}]$ for numerical stability), plus Kenward–Roger contrast SE/df adjustment.
   - Isotropic Exponential (`nlme::corExp(nugget = TRUE)`) / Gaussian (`nlme::corGaus(nugget = TRUE)`).
4. **2D Penalized Spline Spatial Model (`spline_2d`):**
   $$y_p = \mu + \tau_{k(p)} + f_{\text{PS}}(r_p, c_p) + u_{r(p)} + v_{c(p)} + \varepsilon_p$$
   Fitted via REML tensor-product P-splines (`mgcv::gam(..., method = "REML")` with `te(row, col, bs = "ps", k = c(k_r, k_c))` + random row/col smooths `s(row, bs="re")`, `s(col, bs="re")`, or `SpATS::SpATS()` when available), ensuring $k_r \le R - 1, k_c \le C - 1$ to prevent overspecification on small grids!
5. **Contrast Estimation & Testing (`treatment_contrasts.R`):**
   Given contrast matrix $\mathbf{K} \in \mathbb{R}^{q \times t}$ ($\mathbf{K}\mathbf{1}_t = \mathbf{0}$):
   - Point estimates: $\hat{\boldsymbol{\theta}} = \mathbf{K}\hat{\boldsymbol{\tau}}$, covariance $\widehat{\Sigma}_{\hat{\theta}} = \mathbf{K} \widehat{\text{Cov}}(\hat{\boldsymbol{\tau}}) \mathbf{K}^T$.
   - Global test: For $(t-1) \times t$ full-rank contrast basis $\mathbf{C}$ (e.g., Helmert or pairwise basis),
     $$F_{\text{global}} = \frac{1}{t-1} (\mathbf{C}\hat{\boldsymbol{\tau}})^T \left(\mathbf{C}\widehat{\text{Cov}}(\hat{\boldsymbol{\tau}})\mathbf{C}^T\right)^{-1} (\mathbf{C}\hat{\boldsymbol{\tau}}) \;\sim\; F_{t-1,\, \nu_{\text{global}}}$$
   - Per-contrast $j \in \{1,\dots,q\}$: $t_j = \hat{\theta}_j / \widehat{\text{SE}}(\hat{\theta}_j)$ vs. $t_{\nu_j, 1 - \alpha/2}$; $95\%$ CI: $\hat{\theta}_j \pm t_{\nu_j, 1 - \alpha/2}\,\widehat{\text{SE}}(\hat{\theta}_j)$.
   - Multiple comparison adjustments recorded alongside unadjusted $p$-values: Holm, Tukey–Kramer (when single scalar variance scale or studentized range applies), and Benjamini–Hochberg FDR.
6. **Non-Convergence & Failure Taxonomy (Never Silently Discarded):**
   Every fit returns a structured status code:
   - `"converged_valid"`: finite estimates, PD treatment contrast covariance, $\nu > 0$, convergence code 0.
   - `"boundary_singular"`: converged at $\hat{\sigma}_{\text{rand}}^2 \approx 0$ or $\hat{\psi} \approx 1$ (valid point estimates, flagged for boundary effects).
   - `"disconnected_design"`: missing plots broke connectedness ($\text{rank}(C_{\text{trt}}^{\text{obs}}) < t-1$).
   - `"non_converged"`: optimizer failed / iteration limit / error thrown.
   - `"invalid_vcov"`: Hessian / contrast variance non-PD or non-finite SEs.

---

## 7. Estimands & Monte Carlo Performance Metrics (`performance_metrics.R`)

Let $\theta_j = \tau_{a_j} - \tau_{b_j}$ ($j = 1, \dots, q = \binom{t}{2}$) be all pairwise treatment contrasts, and let $M$ be total simulation replicates, of which $M_{\text{est}}$ are estimable (connected) and $M_{\text{conv}}$ yield `"converged_valid"` (or `"boundary_singular"` when analyzed inclusively with explicit indicator). All primary inferential averages are reported over $M_{\text{valid}}$ alongside exact `convergence_rate` $= M_{\text{valid}} / M$ and `estimable_rate` $= M_{\text{est}} / M$.

| Metric | Mathematical Definition | Monte Carlo Standard Error (MCSE) |
|---|---|---|
| **Signed Contrast Bias** (per pair $j$) | $\widehat{\text{Bias}}_j = \frac{1}{M_{\text{valid}}} \sum_{m=1}^{M_{\text{valid}}} (\hat{\theta}_j^{(m)} - \theta_j)$ | $\sqrt{\frac{S_{\hat{\theta}_j}^2}{M_{\text{valid}}}}$ where $S_{\hat{\theta}_j}^2 = \frac{1}{M_{\text{valid}}-1}\sum_m (\hat{\theta}_j^{(m)} - \bar{\hat{\theta}}_j)^2$ |
| **Mean Absolute Bias (MAB)** | $\text{MAB} = \frac{1}{q} \sum_{j=1}^q |\widehat{\text{Bias}}_j|$ | Upper bound / bootstrap or $\frac{1}{q}\sqrt{\sum_j \text{MCSE}(\widehat{\text{Bias}}_j)^2}$ (report per-contrast max $|\widehat{\text{Bias}}_j|$ too) |
| **Mean Absolute Error (MAE)** | $\text{MAE} = \frac{1}{q M_{\text{valid}}} \sum_{j=1}^q \sum_{m=1}^{M_{\text{valid}}} |\hat{\theta}_j^{(m)} - \theta_j|$ | $\sqrt{\frac{\widehat{\text{Var}}_m(\frac{1}{q}\sum_j |\hat{\theta}_j^{(m)}-\theta_j|)}{M_{\text{valid}}}}$ |
| **Root Mean Squared Error (RMSE)** | $\text{RMSE}_j = \sqrt{\frac{1}{M_{\text{valid}}} \sum_m (\hat{\theta}_j^{(m)} - \theta_j)^2}$, $\overline{\text{RMSE}} = \sqrt{\frac{1}{q}\sum_j \text{RMSE}_j^2}$ | $\text{MCSE}(\widehat{\text{MSE}}) = \sqrt{\frac{\widehat{\text{Var}}_m(\text{SE}_m^2)}{M_{\text{valid}}}}$, $\text{MCSE}(\overline{\text{RMSE}}) \approx \frac{\text{MCSE}(\overline{\text{MSE}})}{2\,\overline{\text{RMSE}}}$ |
| **Empirical vs. Model SE Ratio** | $\text{EmpSE}_j = S_{\hat{\theta}_j}$, $\text{ModSE}_j = \sqrt{\frac{1}{M_{\text{valid}}}\sum_m \widehat{\text{SE}}_j^{(m)2}}$, Ratio $= \frac{\overline{\text{ModSE}}}{\overline{\text{EmpSE}}}$ | $\text{MCSE}(\text{EmpSE}_j) \approx \frac{\text{EmpSE}_j}{\sqrt{2(M_{\text{valid}}-1)}}$ |
| **Average Contrast Variance** | $\bar{v}_{\text{emp}} = \frac{1}{q}\sum_j \text{EmpSE}_j^2$, $\;\bar{v}_{\text{mod}} = \frac{1}{q}\sum_j \text{ModSE}_j^2$ | Via $\widehat{\text{Var}}$ sample variance across $m$ |
| **Relative Efficiency (RE)** | $\text{RE}_{\text{MSE}}(D, A \mid D_0, A_0) = \frac{\overline{\text{MSE}}(D_0, A_0)}{\overline{\text{MSE}}(D, A)} \cdot \frac{N_0}{N}$ | Paired delta-method (leveraging CRN correlation $\text{Cov}(\overline{\text{SE}}_m^2, \overline{\text{SE}}_{0,m}^2)$!) |
| **Global Type I Error / Power** | $\hat{p}_{\text{glob}} = \frac{1}{M_{\text{valid}}} \sum_m \mathbf{1}(p_{\text{glob}}^{(m)} < \alpha)$ (Type I under $\boldsymbol{\tau}=\mathbf{0}$; Power under $\boldsymbol{\tau}\ne\mathbf{0}$; $\text{FNR}_{\text{glob}} = 1 - \text{Power}$) | $\sqrt{\frac{\hat{p}_{\text{glob}}(1 - \hat{p}_{\text{glob}})}{M_{\text{valid}}}}$ |
| **Pairwise FPR, FWER & FNR** | Over null pairs $\mathcal{P}_0 = \{j:\theta_j=0\}$: $\text{FPR} = \frac{1}{|\mathcal{P}_0| M_{\text{valid}}}\sum_{j\in\mathcal{P}_0, m}\mathbf{1}(p_{jm}<\alpha)$, $\text{FWER} = \frac{1}{M_{\text{valid}}}\sum_m \mathbf{1}(\exists j\in\mathcal{P}_0: p_{jm}<\alpha)$. Over active pairs $\mathcal{P}_1$: $\text{FNR} = 1 - \text{Power}_{\text{pair}}$ | $\sqrt{\frac{\widehat{\text{Var}}_m(\text{Rate}_m)}{M_{\text{valid}}}}$ (accounts for within-iteration correlation across pairs!) |
| **95% CI Coverage & Width** | $\widehat{\text{Cov}} = \frac{1}{q M_{\text{valid}}}\sum_{j,m} \mathbf{1}(\theta_j \in [\hat{L}_{jm}, \hat{U}_{jm}])$, $\;\overline{W} = \frac{1}{q M_{\text{valid}}}\sum_{j,m}(\hat{U}_{jm}-\hat{L}_{jm})$ | $\sqrt{\frac{\widehat{\text{Var}}_m(\overline{\text{Cov}}_m)}{M_{\text{valid}}}}$ (clustered across contrasts within $m$!) and $\sqrt{\frac{\widehat{\text{Var}}_m(\overline{W}_m)}{M_{\text{valid}}}}$ |
| **Computational Metrics** | Median & IQR runtime (s), `convergence_rate`, `estimable_rate`, `boundary_rate`, peak memory allocation (`gc()` / `profmem` optional) | Quantiles / Binomial MCSE |

> [!NOTE]
> Notice the **clustered MCSE formula** for multi-contrast averages ($\text{Coverage}_m$, $\text{FPR}_m$, $\text{MSE}_m$): averaging across the $q = 15$ correlated pairs within a single simulated field first ($\bar{Z}_m = \frac{1}{q}\sum_{j=1}^q Z_{jm}$) and computing $\sqrt{\widehat{\text{Var}}(\bar{Z}_m)/M_{\text{valid}}}$ gives the *exact* variance without assuming the $q$ contrasts are independent!

---

## 8. Monte Carlo Simulation Engine & Corrected Section 9 Study (`benchmarking.R`)

### 8.1 Reproducible Parallel RNG Architecture
- Always enforce `RNGkind("L'Ecuyer-CMRG")`.
- Pre-derive deterministic, independent 6-integer seeds for each iteration $m \in \{1, \dots, M\}$ using `parallel::nextRNGStream()` before spawning workers:
  - Stream `field_seed[m]`: generates spatial trend $f^{(m)}$ (if random) and error realization $\boldsymbol{\varepsilon}^{(m)}$.
  - Stream `miss_seed[m]`: generates missingness mask $\mathcal{M}^{(m)}$.
  - Stream `design_seed[d, m]`: generates design randomization $\pi_d^{(m)}$ for design $d$.
- **Property:** Sequential execution (`n_cores = 1`) and parallel execution (`n_cores = k` via PSOCK cluster) produce **bit-for-bit identical** outputs for every design, scenario, and metric.

### 8.2 Initial Restricted Benchmark Matrix (Section 9, Statistically Corrected)
- **Simulation Parameters:** $t = 6$, $\alpha = 0.05$, $M = 1{,}000$ development iterations (with scalability to $M = 5{,}000$–$10{,}000$ for final precision where $\text{MCSE}(\alpha) \le 0.003$), marginal $\sigma^2 = 1.0$.
- **Treatment Effect Regimes:**
  1. **Global Null:** $\boldsymbol{\tau} = (0, 0, 0, 0, 0, 0)^T$ (evaluates global Type I error, pairwise FPR/FWER, CI coverage, RMSE).
  2. **Mixed Partial-Null Alternative:** $\boldsymbol{\tau} = (-0.50, -0.50, 0, 0, 0.50, 0.50)^T$ (3 true null pairs $\mathcal{P}_0$, 12 non-null pairs $\mathcal{P}_1$ with effect sizes $\delta \in \{0.5\sigma, 1.0\sigma\}$ — simultaneously measures Global Power, Pairwise Power, FNR, FPR on $\mathcal{P}_0$, RMSE, and Coverage!).
- **Field Conditions (3 Core + Spatial Robustness):**
  1. **Homogeneous:** $f = 0$, $\boldsymbol{\varepsilon} \sim \mathcal{N}(0, I_N)$.
  2. **Linear Fertility Gradient:** $f(\tilde{x}, \tilde{y}) = 2.0\tilde{x} + 0.5\tilde{y}$ (row-dominated span $4\sigma$, minor column slope $1\sigma$), $\boldsymbol{\varepsilon} \sim \mathcal{N}(0, I_N)$.
  3. **Spatially Correlated Errors:** $f = 0$, separable $\text{AR}(1) \otimes \text{AR}(1)$ with $\rho_r = 0.70, \rho_c = 0.50$, nugget $\psi = 0.20$, total marginal $\sigma^2 = 1.0$.
- **Two Resource-Consistent Design Suites:**
  - **Suite A ($12 \times 12$, $N=144, r=24$):** `CRD`, `RCBD_row` ($1\times 6$ blocks), `RCBD_col` ($6\times 1$ blocks), `RCBD_rect` ($2\times 3$ blocks), `Rep_LSD` ($4 \times (6\times 6)$ squares), `RowCol_FSq` ($12\times 12$ balanced $F(12; 2^6)$), `SpatialOpt` (safeguarded $\epsilon$-pool).
  - **Suite B ($6 \times 6$, $N=36, r=6$):** `CRD`, `RCBD_row`, `RCBD_rect`, `LSD_single` ($6\times 6$ single Latin square), `RowCol_6x6`.
- **Analysis Procedures Evaluated (per compatibility table):** Classical Type III OLS (`lm_fixed`), Random-Strata Mixed Model (`lmm_reml`), Parametric Spatial GLS (`gls_ar1xar1_nugget` with KR/Satterthwaite correction), and 2D P-Spline REML (`spline_2d`).

---

## 9. Proposed Package File Architecture Mapping

| File | Primary Responsibility & Key S3 Classes / Functions |
|---|---|
| `R/field_generation.R` | `create_field_grid()`, `evaluate_field_trend()`, `compute_adjacency()`, `simulate_missing_plots()`; S3 class `agri_field` |
| `R/treatment_generation.R` | `define_treatments()`, `contrast_matrix()`, `validate_replication()`; S3 class `agri_treatments` |
| `R/randomization.R` | `randomize_permutation()`, `jacobson_matthews_ls()`, `check_design_connectedness()`, `design_efficiency()` |
| `R/design_crd.R` | `design_crd()` (S3 class `agri_design`) |
| `R/design_rcbd.R` | `design_rcbd()` with explicit $(b_r \times b_c)$ spatial block tiling |
| `R/design_latin_square.R` | `design_latin_square()` (single $t\times t$ + explicit `design_replicated_lsd()`) |
| `R/design_row_column.R` | `design_row_column()` (F-squares + connected optimal incomplete row-column) |
| `R/design_bibd.R` | `design_bibd()` (strict 5-condition + BRC + exact $N N^T$ verification) |
| `R/design_alpha_lattice.R` | `design_alpha_lattice()` ($\alpha(0,1)$ / $\alpha(0,1,2)$ + contiguous spatial replicate/block tiling) |
| `R/spatial_optimization.R` | `design_spatial_optimal()` (GLS A-optimality SA + `"epsilon_pool"` / `"deterministic"` safeguards) |
| `R/error_generation.R` | `build_covariance_matrix()`, `validate_covariance_matrix()`, `simulate_spatial_errors()` (all 8 covariances + heteroscedasticity + non-normal innovations) |
| `R/model_fitting.R` | `fit_design_model()`, `check_model_compatibility()`, `fit_lm_type3()`, `fit_lmm_reml()`, `fit_gls_spatial()`, `fit_spline_2d()` |
| `R/treatment_contrasts.R` | `estimate_contrasts()`, `kr_satterthwaite_adjust()`, `adjust_contrast_pvalues()` |
| `R/diagnostics.R` | `diagnose_fit()` (residual normality, Brown–Forsythe variance, Moran's $I$, Cook's $D$, empirical semivariogram) |
| `R/performance_metrics.R` | `summarize_simulation_metrics()`, `compute_mcse()`, `compute_relative_efficiency()` |
| `R/benchmarking.R` | `run_benchmark()`, `simulate_one_trial()`, L'Ecuyer-CMRG parallel stream dispatcher |

---

## 10. Statistical & Software Validation Matrix

Every module must satisfy the following **independent mathematical invariants, oracle cross-checks, toy-example hand calculations, and automated software test gates** before the corresponding milestone is closed:

| Module | Mathematical Invariant / Property to Verify | Independent Analytical / Oracle Cross-Check | Small Toy Verification Case | Automated Test Gate (`testthat`) |
|---|---|---|---|---|
| **Field & Trends** (`field_generation.R`) | Coordinate centering $\sum f(x,y) = 0$; $N_{\text{active}}$ matches mask; adjacency matrix symmetric with zero diagonal | Closed-form $\sum_{r,c} \tilde{x}_r = 0$, Rook edge count $= 2RC - R - C$ | $3 \times 4$ grid ($N=12$): 17 Rook edges, exact coordinates at $\Delta_r=2, \Delta_c=1$ | Exact equality to analytic edge counts & zero-mean trend tolerance $<10^{-12}$ |
| **CRD & RCBD** (`design_crd.R`, `design_rcbd.R`) | Exact $\mathbf{r}$; every RCBD block contains $\{1,\dots,t\}$ once; contiguous block tiles; $E_A = E_D = 1$; empirical distribution of assignment frequencies over $K=2{,}000$ draws passes $\chi^2$ uniformity test | Combinatorial $\chi^2$ goodness-of-fit ($p > 0.01$); `stats::aov()` matches hand ANOVA SS & $F$ to $10^{-10}$ | $t=3, b=4$ ($4 \times 3$ grid, $2\times 3$? No, $1\times 3$ blocks): verify manual SSBlock, SSTrt, SSE | Structural checks + uniformity $\chi^2$ test + infeasible block tiling error tests |
| **Latin Square** (`design_latin_square.R`) | Every row and every col is a permutation of $\{1,\dots,t\}$; $E_A=E_D=1$; Jacobson–Matthews visits **all 2 isotopy classes of $4 \times 4$ squares** (and uniform reduced squares for $t=4$: 4 reduced squares, 576 total squares!) | For $t=4$: test observed counts across all 4 reduced classes (should be $3:1:1:1$ or uniform within class symmetry; specifically 576 total squares split 144 vs 432 across 2 isotopy classes!) via $\chi^2$ test! | $4 \times 4$ LSD ($t=4$): exact residual $df = 6$, manual orthogonal ANOVA matches `lm()` | Row/col permutation invariants + $t=4$ isotopy coverage $\chi^2$ test + reject $12\times 12, t=6$ single LSD |
| **Row-Column** (`design_row_column.R`) | Connectedness $\text{rank}(C_{\text{trt}}) = t - 1$; F-square row/col counts $= C/t, R/t$; incomplete RCD non-negative $E_A \in (0,1]$; residual $df > 0$ | Exact $C_{\text{trt}}$ eigenvalues vs `eigen(X_tau' (I - P_0) X_tau)`; manual Type III OLS on $3\times 4, t=3$ | $4\times 6, t=2$ or $6\times 6, t=6$ vs $4\times 6, t=4$ incomplete RCD | Connectivity check, rank test, reject $R=1$ or $df_{\text{res}} \le 0$, F-square balance check |
| **BIBD** (`design_bibd.R`) | Exact $N N^T = (r-\lambda)I_v + \lambda J_v$; Fisher $b \ge v$; BRC rejection; canonical $E_A = \frac{\lambda v}{rk}$ verified against $\text{eigen}(C_{\text{trt}})$ | Exact analytical formula $\lambda_2(C_{\text{trt}}) = \dots = \lambda_v(C_{\text{trt}}) = \frac{\lambda v}{k}$ | $(v=4, b=6, r=3, k=2, \lambda=1)$ ($E_A = 2/3$); $(v=7, b=7, r=3, k=3, \lambda=1)$ Fano plane ($E_A = 7/9$); reject $(v=6, b=10, r=5, k=4)$ & $(v=22, b=22, k=7, \lambda=2)$ | Exact $N N^T$ identity, $E_A$ formula match $<10^{-12}$, error thrown on impossible parameter sets |
| **Alpha-Lattice** (`design_alpha_lattice.R`) | Every replicate contains $\{1,\dots,v\}$ once; block size $k$; contiguous spatial blocks; $\alpha(0,1)$ concurrence check; $C_{\text{trt}}$ connected | Compare intrablock & REML treatment BLUEs/SEs on textbook $v=6$ or $v=12$ example against exact `nlme::lme()` hand matrix algebra | $v=12, k=3, s=4, r=3$ ($6\times 6$ or $3\times 12$): verify $\lambda_{ii'} \in \{0, 1\}$, exact resolvability | Resolvability, spatial contiguity, prime-$v$ rejection, concurrence spectrum bounds |
| **Spatial Opt** (`spatial_optimization.R`) | Monotonic improvement $\Phi_A(D_{\text{opt}}) \le \Phi_A(D_{\text{init}})$; `"epsilon_pool"` produces $>1$ distinct spatial partitions and respects $\Phi_A \le (1+\epsilon)\Phi_A^*$; label uniformity over $t!$ | Direct matrix solve of $\operatorname{tr}(C_{\text{GLS}}^+)$ agrees with rank-2 incremental update to $<10^{-10}$ | $4 \times 4, t=4$, AR(1) $\rho=0.7$: verify exact GLS contrast trace vs brute-force matrix inversion | Incremental vs full $\Phi_A$ equality, label entropy, $\epsilon$-bound check |
| **Error & Covariance** (`error_generation.R`) | Symmetry $\|\Sigma - \Sigma^T\|_\infty < 10^{-12}$; $\lambda_{\min}(\Sigma) > 0$; unit diagonal of $R(\theta)$; empirical $\widehat{\text{Cov}}(\boldsymbol{\varepsilon})$ across $K=5{,}000$ draws converges to $\Sigma$ (Frobenius / elementwise SE test) | Kronecker $L_r \otimes L_c$ matches dense `chol(kronecker(R_r, R_c))` to $<10^{-12}$; Paciorek–Schervish SPD across variable tensors; Gaussian kernel error/guard when $\psi=0$ & $\kappa > 10^{10}$ | $3\times 3$ grid AR(1) $\otimes$ AR(1) ($\rho_r=0.6, \rho_c=0.4$): hand-check $\Sigma_{(1,1),(2,3)} = 0.6^1 \cdot 0.4^2 = 0.096$ | All 8 covariances PD + exact analytical entries + MC empirical covariance convergence + invalid-bound rejection |
| **Model Fitting & Contrasts** (`model_fitting.R`, `treatment_contrasts.R`) | Balanced Type III LM matches `stats::aov()` to $10^{-10}$; `lmm_reml` matches `nlme::lme()` to $10^{-7}$; KR/Satterthwaite $df$ exact for balanced RCBD/LSD ($df=(t-1)(b-1)$); missing-plot disconnected design flagged `disconnected_design` | Cross-check `fit_gls_spatial()` REML log-likelihood & $\hat{\boldsymbol{\beta}}$ against `nlme::gls()` (for Exp/Gaus/1D-AR1) and direct `optim()` + `determinant()` reference; check KR vs known exact balanced $F$ df | 4-trt RCBD w/ 1 missing plot: manual Yates/Type-III contrast SE matches `fit_lm_type3()` to $<10^{-10}$ | Oracle agreement tests, compatibility guard tests, KR $df$ exactness on balanced cases, zero silent failure drops |
| **Metrics & Parallel RNG** (`performance_metrics.R`, `benchmarking.R`) | Sequential (`cores=1`) vs parallel (`cores=2,4`) outputs bitwise identical (`identical()`); MCSE matches exact empirical SD across repeated independent 200-iter meta-batches; null CRD/RCBD/LSD empirical Type I error $\in [0.036, 0.064]$ at $M=1{,}000$ | Compare `compute_mcse()` against analytical formulas (Morris et al. 2019); analytical power of balanced CRD/RCBD via `stats::pf(..., ncp = ...)` matches simulated power within $2.5 \times \text{MCSE}$! | 6-trt CRD under $H_0$ & $\delta=1\sigma$ ($M=1{,}000$): simulated global power matches exact non-central $F$ analytical power! | Bitwise parallel reproducibility, analytical vs simulated power match, full convergence accounting |

---

## 11. Open Methodological Decisions Requiring Your Confirmation Before Milestone 2

1. **Package Location in Workspace:** Confirm creating the new package at `c:/Users/lungh/OneDrive - Helwan university(Social Services)/Desktop/g_anti/app1/AgriDesignBench/` as an independent sibling directory to `field_trial_analyser/` and `R-package/`.
2. **Dependency Strategy (`Imports` vs. `Suggests`):** Since R 4.5.1 on this machine currently includes only the 30 base + recommended packages (`nlme`, `Matrix`, `mgcv`, `MASS`, `parallel`, `stats`), confirm:
   - Keeping `AgriDesignBench` **100% functional using base + recommended R in `Imports`** (including native profiled REML for crossed random effects and 2D Kronecker $\text{AR}(1) \otimes \text{AR}(1)$ + nugget), while placing `lme4`, `glmmTMB`, `SpATS`, `emmeans`, `pbkrtest`, `testthat`, `roxygen2`, `lintr` in `Suggests`; **and**
   - Whether you want `testthat` / `roxygen2` (and optionally `lme4`/`SpATS`/`glmmTMB`) installed from CRAN in Milestone 2/5, or whether we should also support a zero-CRAN-dependency test runner alongside `testthat`.
3. **Section 9 Dual-Suite Resolution:** Confirm running both **Suite A ($12 \times 12$, $N=144, t=6$ with Replicated $4\times(6\times 6)$ LSD and $12\times 12$ F-square Row-Column)** and **Suite B ($6 \times 6$, $N=36, t=6$ with single $6\times 6$ LSD)** so no design is penalized by unequal experimental resources.
4. **Spatially Optimized Default Mode:** Confirm defaulting `design_spatial_optimal()` to `"epsilon_pool"` ($\epsilon = 0.02$, symmetry group + label permutation) as the randomization-safeguarded primary allocation, keeping `"deterministic"` strictly as an explicit non-randomized comparator.

Once you approve or adjust these points, I will begin **Milestone 2** (package scaffolding, `field_generation.R`, `treatment_generation.R`, `randomization.R`, `design_crd.R`, `design_rcbd.R`, `design_latin_square.R`, and their automated validation tests).
