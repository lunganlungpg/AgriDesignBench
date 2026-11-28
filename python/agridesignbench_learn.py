"""
AgriDesignBench Python Companion Toolkit
=======================================
An easy-to-learn Python counterpart to the AgriDesignBench R package using
NumPy, Pandas, SciPy, Statsmodels, and Matplotlib. Enables agricultural field
design visualization, spatial covariance simulation, OLS/MixedLM/GLS modeling,
and direct analysis/plotting of AgriDesignBench R Monte Carlo CSV outputs.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.linalg import cholesky
import statsmodels.api as sm
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


PALETTE = [
    "#0072B2", "#E69F00", "#009E73", "#D55E00",
    "#CC79A7", "#56B4E9", "#F0E442", "#332288", "#882255",
]
SHAPES = ["o", "s", "D", "^", "v", "h", "P", "*", "X"]


def create_field_grid(
    nrows: int,
    ncols: int,
    row_spacing: float = 1.0,
    col_spacing: float = 1.0,
) -> pd.DataFrame:
    """Create a rectangular agricultural field grid with centered coordinates."""
    rows, cols = np.meshgrid(np.arange(1, nrows + 1), np.arange(1, ncols + 1), indexing="ij")
    df = pd.DataFrame({
        "plot_id": np.arange(1, nrows * ncols + 1),
        "row": rows.ravel(),
        "col": cols.ravel(),
    })
    df["x"] = (df["row"] - 0.5) * row_spacing
    df["y"] = (df["col"] - 0.5) * col_spacing
    df["x_norm"] = 0.0 if nrows == 1 else (2.0 * (df["row"] - 1) / (nrows - 1)) - 1.0
    df["y_norm"] = 0.0 if ncols == 1 else (2.0 * (df["col"] - 1) / (ncols - 1)) - 1.0
    df.attrs["nrows"] = nrows
    df.attrs["ncols"] = ncols
    return df


def design_crd(field_df: pd.DataFrame, t: int, seed: int = 42) -> pd.DataFrame:
    """Completely Randomized Design (equal replication when t divides N)."""
    rng = np.random.default_rng(seed)
    n = len(field_df)
    if n % t != 0:
        raise ValueError(f"N={n} plots is not evenly divisible by t={t} treatments.")
    reps = n // t
    pool = np.repeat(np.arange(1, t + 1), reps)
    rng.shuffle(pool)
    out = field_df.copy()
    out["trt_idx"] = pool
    out["treatment"] = [f"T{k}" for k in pool]
    out.attrs.update(field_df.attrs)
    out.attrs["design_type"] = "CRD"
    out.attrs["t"] = t
    return out


def design_rcbd(
    field_df: pd.DataFrame,
    t: int,
    orientation: str = "compact",
    seed: int = 42,
) -> pd.DataFrame:
    """Randomized Complete Block Design with contiguous spatial block shapes."""
    rng = np.random.default_rng(seed)
    nrows = int(field_df["row"].max())
    ncols = int(field_df["col"].max())
    if (nrows * ncols) % t != 0:
        raise ValueError("N must be divisible by t for complete blocks.")

    if orientation == "row" and ncols % t == 0:
        br, bc = 1, t
    elif orientation == "col" and nrows % t == 0:
        br, bc = t, 1
    else:
        cands = [(d, t // d) for d in range(1, t + 1)
                 if t % d == 0 and nrows % d == 0 and ncols % (t // d) == 0]
        if not cands:
            raise ValueError(f"Cannot tile {nrows}x{ncols} field into {t}-plot rectangular blocks.")
        br, bc = min(cands, key=lambda rc: rc[0] + rc[1])

    out = field_df.copy()
    n_b_cols = ncols // bc
    blk_r = (out["row"] - 1) // br
    blk_c = (out["col"] - 1) // bc
    out["block_idx"] = blk_r * n_b_cols + blk_c + 1
    out["block"] = [f"B{b}" for b in out["block_idx"]]

    trt_idx = np.zeros(len(out), dtype=int)
    for b in sorted(out["block_idx"].unique()):
        mask = (out["block_idx"] == b).to_numpy()
        trt_idx[mask] = rng.permutation(np.arange(1, t + 1))

    out["trt_idx"] = trt_idx
    out["treatment"] = [f"T{k}" for k in trt_idx]
    out.attrs.update(field_df.attrs)
    out.attrs["design_type"] = f"RCBD ({br}x{bc} blocks)"
    out.attrs["t"] = t
    return out


def design_latin_square(field_df: pd.DataFrame, t: int, seed: int = 42) -> pd.DataFrame:
    """Exact t x t Latin Square Design with orthogonal row, column, and symbol permutations."""
    rng = np.random.default_rng(seed)
    nrows = int(field_df["row"].max())
    ncols = int(field_df["col"].max())
    if nrows != t or ncols != t:
        raise ValueError(f"Single Latin square requires {t}x{t} field, got {nrows}x{ncols}.")

    base = ((np.arange(t)[:, None] + np.arange(t)[None, :]) % t)
    row_perm = rng.permutation(t)
    col_perm = rng.permutation(t)
    sym_perm = rng.permutation(np.arange(1, t + 1))
    M = sym_perm[base[np.ix_(row_perm, col_perm)]]

    out = field_df.copy()
    out["row_factor"] = [f"R{r}" for r in out["row"]]
    out["col_factor"] = [f"C{c}" for c in out["col"]]
    out["trt_idx"] = M[out["row"] - 1, out["col"] - 1]
    out["treatment"] = [f"T{k}" for k in out["trt_idx"]]
    out.attrs.update(field_df.attrs)
    out["square"] = "S1"
    out.attrs["design_type"] = "Latin Square"
    out.attrs["t"] = t
    return out


def design_row_column(field_df: pd.DataFrame, t: int, seed: int = 42) -> pd.DataFrame:
    """Balanced Frequency Square F(R, C; t) when t divides both R and C."""
    rng = np.random.default_rng(seed)
    nrows = int(field_df["row"].max())
    ncols = int(field_df["col"].max())
    if nrows % t != 0 or ncols % t != 0:
        raise ValueError("Frequency square requires t to divide both nrows and ncols.")

    base = ((np.arange(nrows)[:, None] + np.arange(ncols)[None, :]) % t)
    M = rng.permutation(np.arange(1, t + 1))[base[np.ix_(rng.permutation(nrows), rng.permutation(ncols))]]
    out = field_df.copy()
    out["row_factor"] = [f"R{r}" for r in out["row"]]
    out["col_factor"] = [f"C{c}" for c in out["col"]]
    out["trt_idx"] = M[out["row"] - 1, out["col"] - 1]
    out["treatment"] = [f"T{k}" for k in out["trt_idx"]]
    out.attrs.update(field_df.attrs)
    out.attrs["design_type"] = f"Row-Column F({nrows},{ncols};{t})"
    out.attrs["t"] = t
    return out


def build_covariance_matrix(
    field_df: pd.DataFrame,
    error_type: str = "ar1xar1",
    sigma2: float = 1.0,
    nugget: float = 0.2,
    rho_row: float = 0.7,
    rho_col: float = 0.5,
    range_val: float = 3.0,
) -> np.ndarray:
    """Construct validated symmetric positive-definite spatial covariance Sigma."""
    nrows = int(field_df["row"].max())
    ncols = int(field_df["col"].max())
    n = len(field_df)
    if error_type == "independent":
        R_mat = np.eye(n)
    elif error_type == "ar1xar1":
        R_r = rho_row ** np.abs(np.arange(nrows)[:, None] - np.arange(nrows)[None, :])
        R_c = rho_col ** np.abs(np.arange(ncols)[:, None] - np.arange(ncols)[None, :])
        # Kronecker matches row-major ordering of create_field_grid
        R_full = np.kron(R_r, R_c)
        idx = ((field_df["row"] - 1) * ncols + (field_df["col"] - 1)).to_numpy()
        R_mat = R_full[np.ix_(idx, idx)]
    elif error_type == "exp":
        x = field_df["x"].to_numpy()
        y = field_df["y"].to_numpy()
        dmat = np.sqrt((x[:, None] - x[None, :]) ** 2 + (y[:, None] - y[None, :]) ** 2)
        R_mat = np.exp(-dmat / range_val)
    else:
        raise ValueError(f"Unsupported error_type '{error_type}'.")

    R_corr = (1.0 - nugget) * R_mat + nugget * np.eye(n)
    np.fill_diagonal(R_corr, 1.0)
    Sigma = sigma2 * 0.5 * (R_corr + R_corr.T)
    _ = cholesky(Sigma)
    return Sigma


def simulate_spatial_trial(
    layout_df: pd.DataFrame,
    effects: list[float] | np.ndarray | None = None,
    trend_type: str = "linear",
    beta_row: float = 1.5,
    beta_col: float = 0.6,
    error_type: str = "ar1xar1",
    sigma2: float = 1.0,
    nugget: float = 0.2,
    rho_row: float = 0.7,
    rho_col: float = 0.5,
    prop_miss: float = 0.0,
    seed: int = 202,
) -> tuple[pd.DataFrame, np.ndarray]:
    """Simulate Y_ij = mu + tau_k + f(x, y) + eps_ij with spatial covariance and missingness."""
    rng = np.random.default_rng(seed)
    df = layout_df.copy()
    t = int(df["trt_idx"].max())
    if effects is None:
        effects = np.linspace(-0.6, 0.6, t)
    effects = np.asarray(effects, dtype=float) - np.mean(effects)

    xn = df["x_norm"].to_numpy()
    yn = df["y_norm"].to_numpy()
    if trend_type == "homogeneous":
        f_xy = np.zeros(len(df))
    elif trend_type == "linear":
        f_xy = beta_row * xn + beta_col * yn
    elif trend_type == "hotspot":
        f_xy = 2.5 * np.exp(-((xn - 0.35) ** 2 + (yn + 0.25) ** 2) / 0.22)
    elif trend_type == "sinusoidal":
        f_xy = 1.2 * np.sin(np.pi * xn) * np.cos(0.75 * np.pi * yn)
    else:
        f_xy = 2.0 * (xn > 0.0).astype(float)
    f_xy = f_xy - np.mean(f_xy)

    Sigma = build_covariance_matrix(
        df, error_type=error_type, sigma2=sigma2, nugget=nugget,
        rho_row=rho_row, rho_col=rho_col,
    )
    U = cholesky(Sigma, lower=False)
    eps = U.T @ rng.standard_normal(len(df))

    tau = effects[df["trt_idx"].to_numpy() - 1]
    y_lat = 10.0 + tau + f_xy + eps

    is_miss = np.zeros(len(df), dtype=bool)
    if prop_miss > 0:
        n_miss = int(round(prop_miss * len(df)))
        miss_idx = rng.choice(len(df), size=n_miss, replace=False)
        is_miss[miss_idx] = True

    df["trend"] = f_xy
    df["error"] = eps
    df["y_latent"] = y_lat
    df["is_missing"] = is_miss
    df["y"] = np.where(is_miss, np.nan, y_lat)
    df.attrs.update(layout_df.attrs)
    return df, Sigma


def fit_models_comparison(
    trial_df: pd.DataFrame,
    true_effects: np.ndarray,
    Sigma: np.ndarray | None = None,
) -> pd.DataFrame:
    """Fit Statsmodels OLS, MixedLM (when blocked), and spatial GLS for easy comparison."""
    obs = trial_df.dropna(subset=["y"]).copy()
    obs_idx = obs.index.to_numpy()
    t = len(true_effects)
    true_eff = np.asarray(true_effects, dtype=float) - np.mean(true_effects)
    true_diffs = true_eff[1:] - true_eff[0]

    rows = []

    def _summarize(name: str, res_obj) -> dict:
        names = list(res_obj.params.index)
        idx = [names.index(f"C(treatment)[T.T{k}]") for k in range(2, t + 1)]
        est = np.asarray([res_obj.params.iloc[i] for i in idx], dtype=float)
        se = np.asarray([res_obj.bse.iloc[i] for i in idx], dtype=float)
        rmse = float(np.sqrt(np.mean((est - true_diffs) ** 2)))
        return {"model": name, "pairwise_vs_T1_rmse": rmse, "mean_se": float(np.mean(se))}

    # 1. Unblocked OLS
    m_ols = smf.ols("y ~ C(treatment)", data=obs).fit()
    rows.append(_summarize("Statsmodels OLS (CRD)", m_ols))

    # 2. Fixed-Block OLS + MixedLM when blocks exist
    if "block" in obs.columns:
        m_blk = smf.ols("y ~ C(treatment) + C(block)", data=obs).fit()
        rows.append(_summarize("Statsmodels OLS + Block", m_blk))
        m_lmm = smf.mixedlm("y ~ C(treatment)", data=obs, groups=obs["block"]).fit(reml=True)
        rows.append(_summarize("Statsmodels MixedLM (REML)", m_lmm))
    elif "row_factor" in obs.columns and "col_factor" in obs.columns:
        m_rc = smf.ols("y ~ C(treatment) + C(row_factor) + C(col_factor)", data=obs).fit()
        rows.append(_summarize("Statsmodels Row-Column OLS", m_rc))

    # 3. GLS with spatial covariance
    if Sigma is not None:
        S_obs = Sigma[np.ix_(obs_idx, obs_idx)]
        m_gls = smf.gls("y ~ C(treatment)", data=obs, sigma=S_obs).fit()
        rows.append(_summarize("Statsmodels Spatial GLS", m_gls))

    return pd.DataFrame(rows)


def plot_field_art(
    df: pd.DataFrame,
    title: str = "Field Layout & Shapes",
    layer: str | None = None,
    out_path: str | None = None,
) -> plt.Figure:
    """Render geometric plot art with block borders, colorblind shapes, and optional heatmap."""
    nrows = int(df["row"].max())
    ncols = int(df["col"].max())
    t = int(df["trt_idx"].max())

    fig, ax = plt.subplots(figsize=(max(6.0, ncols * 0.65), max(5.0, nrows * 0.6)))
    ax.set_xlim(0.4, ncols + 0.6)
    ax.set_ylim(nrows + 0.6, 0.4)
    ax.set_aspect("equal")

    if layer is not None and layer in df.columns:
        mat = np.full((nrows, ncols), np.nan)
        mat[df["row"].to_numpy() - 1, df["col"].to_numpy() - 1] = df[layer].to_numpy()
        im = ax.imshow(mat, extent=(0.5, ncols + 0.5, nrows + 0.5, 0.5),
                       cmap="YlGnBu" if layer == "y" else "RdBu_r", alpha=0.82)
        fig.colorbar(im, ax=ax, shrink=0.82, label=layer)

    for _, row in df.iterrows():
        c, r = int(row["col"]), int(row["row"])
        k = int(row["trt_idx"]) - 1
        miss = bool(row["is_missing"]) if "is_missing" in df.columns else False
        col = PALETTE[k % len(PALETTE)]
        if layer is None:
            ax.add_patch(Rectangle((c - 0.46, r - 0.46), 0.92, 0.92,
                                   facecolor=col, alpha=0.18, edgecolor="#cbd5e1", lw=0.8))
        if miss:
            ax.plot([c - 0.3, c + 0.3], [r - 0.3, r + 0.3], color="#dc2626", lw=2)
            ax.plot([c - 0.3, c + 0.3], [r + 0.3, r - 0.3], color="#dc2626", lw=2)
        else:
            ax.scatter(c, r, s=260, marker=SHAPES[k % len(SHAPES)],
                       facecolor=col, edgecolor="#111827", linewidth=0.9, zorder=3)
            ax.text(c, r, f"T{k + 1}", color="white", ha="center", va="center",
                    fontsize=7.5, fontweight="bold", zorder=4)

    if "block_idx" in df.columns:
        gmat = np.full((nrows, ncols), -1)
        gmat[df["row"].to_numpy() - 1, df["col"].to_numpy() - 1] = df["block_idx"].to_numpy()
        for r in range(nrows):
            for c in range(ncols):
                cur = gmat[r, c]
                if r == 0 or gmat[r - 1, c] != cur:
                    ax.plot([c + 0.5, c + 1.5], [r + 0.5, r + 0.5], color="#0f172a", lw=2.2)
                if r == nrows - 1 or gmat[r + 1, c] != cur:
                    ax.plot([c + 0.5, c + 1.5], [r + 1.5, r + 1.5], color="#0f172a", lw=2.2)
                if c == 0 or gmat[r, c - 1] != cur:
                    ax.plot([c + 0.5, c + 0.5], [r + 0.5, r + 1.5], color="#0f172a", lw=2.2)
                if c == ncols - 1 or gmat[r, c + 1] != cur:
                    ax.plot([c + 1.5, c + 1.5], [r + 0.5, r + 1.5], color="#0f172a", lw=2.2)

    ax.set_xticks(range(1, ncols + 1))
    ax.set_yticks(range(1, nrows + 1))
    ax.set_xlabel("Column")
    ax.set_ylabel("Row")
    ax.set_title(title or df.attrs.get("design_type", "Agricultural Field Layout"))
    fig.tight_layout()
    if out_path:
        fig.savefig(out_path, dpi=150)
    return fig


def plot_benchmark_csv(
    csv_path: str,
    scenario_filter: str = "A6_Spatial_Alt",
    out_path: str | None = None,
) -> plt.Figure:
    """Load an AgriDesignBench R Monte Carlo CSV summary and plot RMSE + Power with MCSE bars."""
    df = pd.read_csv(csv_path)
    sub = df[df["scenario"] == scenario_filter].copy()
    if sub.empty:
        raise ValueError(f"Scenario '{scenario_filter}' not found in {csv_path}.")

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))
    y_pos = np.arange(len(sub))

    axes[0].barh(y_pos, sub["rmse"], xerr=1.96 * sub["rmse_mcse"],
                 color="#0284c7", alpha=0.88, capsize=3)
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(sub["strategy"], fontsize=9)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Pairwise RMSE (+/- 1.96 MCSE)")
    axes[0].set_title(f"{scenario_filter}: Estimation Error")

    pwr_col = "global_power" if sub["global_power"].notna().any() else "global_type1_error"
    axes[1].barh(y_pos, sub[pwr_col], xerr=1.96 * sub["global_rejection_mcse"],
                 color="#059669", alpha=0.88, capsize=3)
    axes[1].set_yticks(y_pos)
    axes[1].set_yticklabels([])
    axes[1].invert_yaxis()
    axes[1].set_xlabel(pwr_col.replace("_", " ").title())
    axes[1].set_title(f"{scenario_filter}: Detection Calibration")
    if pwr_col == "global_type1_error":
        axes[1].axvline(0.05, color="#dc2626", ls="--", lw=1.5)

    fig.tight_layout()
    if out_path:
        fig.savefig(out_path, dpi=150)
    return fig
