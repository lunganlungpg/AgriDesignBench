"""
AgriDesignBench R <-> Python Interoperability Examples
=====================================================
Option A (rpy2): Call R's AgriDesignBench directly from Python.
Option B (CSV/JSON): Exchange fieldbooks and benchmark CSVs across both languages.
"""

from pathlib import Path
import pandas as pd


def load_r_benchmark_results(repo_root: str = ".") -> pd.DataFrame:
    """Zero-dependency bridge reading AgriDesignBench R Monte Carlo CSV tables."""
    root = Path(repo_root)
    dfs = []
    for name in [
        "suiteA_12x12_summary.csv",
        "suiteB_6x6_summary.csv",
        "suiteC_robustness_summary.csv",
    ]:
        p = root / "results" / name
        if p.exists():
            sub = pd.read_csv(p)
            sub["suite_file"] = name
            dfs.append(sub)
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def run_via_rpy2_example() -> None:
    """Example calling AgriDesignBench R functions inside Python via rpy2."""
    try:
        import rpy2.robjects as ro
        from rpy2.robjects import pandas2ri
        from rpy2.robjects.conversion import localconverter
    except ImportError:
        print("Optional `rpy2` not installed; using direct CSV bridge instead.")
        df = load_r_benchmark_results(".")
        if not df.empty:
            print(df[["scenario", "strategy", "rmse", "ci_coverage", "relative_efficiency_mse"]].head(8))
        return

    ro.r(
        """
        library(AgriDesignBench)
        fld <- create_field_grid(6, 6)
        des <- design_latin_square(fld, 6, seed = 42)
        td  <- simulate_trial_data(des, trend_type = "linear",
                                   error_type = "ar1xar1",
                                   error_params = list(rho_row = 0.7, rho_col = 0.5),
                                   seed = 99)
        trial_df <- td$data
        """
    )
    with localconverter(ro.default_converter + pandas2ri.converter):
        py_trial_df = ro.conversion.rpy2py(ro.globalenv["trial_df"])
    print(py_trial_df.head())


if __name__ == "__main__":
    run_via_rpy2_example()
