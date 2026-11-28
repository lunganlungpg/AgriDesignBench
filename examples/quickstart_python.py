"""
AgriDesignBench 5-Minute Python Quickstart
==========================================
Run from the AgriDesignBench repository root:
    python examples/quickstart_python.py
"""

from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from agridesignbench_learn import (
    create_field_grid,
    design_crd,
    design_rcbd,
    design_latin_square,
    design_row_column,
    simulate_spatial_trial,
    fit_models_comparison,
    plot_field_art,
    plot_benchmark_csv,
)


def main() -> None:
    out_dir = ROOT / "figures"
    out_dir.mkdir(exist_ok=True)

    # 1. Create a 6x6 rectangular field and compare 3 classic designs visually
    fld6 = create_field_grid(6, 6)
    d_crd = design_crd(fld6, t=6, seed=101)
    d_rcbd = design_rcbd(fld6, t=6, orientation="compact", seed=102)
    d_lsd = design_latin_square(fld6, t=6, seed=103)

    print("1. Layout preview (first 6 plots of Compact RCBD):")
    print(d_rcbd[["plot_id", "row", "col", "block", "treatment"]].head(6).to_string(index=False))

    # 2. Simulate fertility gradient + AR(1)xAR(1) spatial noise + 10% missing plots
    true_effects = [-0.6, -0.4, -0.1, 0.1, 0.4, 0.6]
    td_rcbd, Sigma = simulate_spatial_trial(
        d_rcbd,
        effects=true_effects,
        trend_type="linear",
        beta_row=1.8,
        beta_col=0.7,
        error_type="ar1xar1",
        sigma2=0.9,
        nugget=0.15,
        rho_row=0.75,
        rho_col=0.55,
        prop_miss=0.10,
        seed=202,
    )

    # 3. Compare Statsmodels OLS, Block-OLS, MixedLM, and Spatial GLS
    comp = fit_models_comparison(td_rcbd, true_effects=true_effects, Sigma=Sigma)
    print("\n2. Statsmodels Estimation Comparison on Simulated Spatial RCBD:")
    print(comp.to_string(index=False))

    # 4. Generate Python SVG visual layout + benchmark summary plot from R CSV results
    fig1 = plot_field_art(
        td_rcbd,
        title="Python View: 6x6 Compact RCBD + Yield Surface + 10% Missingness",
        layer="y",
        out_path=str(out_dir / "python_rcbd_surface.svg"),
    )
    print(f"\nSaved Python layout/surface figure -> {out_dir / 'python_rcbd_surface.svg'}")

    csv_a = ROOT / "results" / "suiteA_12x12_summary.csv"
    if csv_a.exists():
        fig2 = plot_benchmark_csv(
            str(csv_a),
            scenario_filter="A6_Spatial_Alt",
            out_path=str(out_dir / "python_suiteA_spatial.svg"),
        )
        print(f"Saved Python benchmark summary figure -> {out_dir / 'python_suiteA_spatial.svg'}")

    # Also verify 12x12 Row-Column F-square helper cleanly
    fld12 = create_field_grid(12, 12)
    d_fsq = design_row_column(fld12, t=6, seed=303)
    assert len(d_fsq) == 144 and d_fsq["treatment"].nunique() == 6
    assert len(d_crd) == 36 and len(d_lsd) == 36


if __name__ == "__main__":
    main()
