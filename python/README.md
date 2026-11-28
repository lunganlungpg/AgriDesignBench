# AgriDesignBench Python Companion & R–Python Bridge

This folder provides an easy-to-learn Python counterpart to **AgriDesignBench** (`agridesignbench_learn.py`) built on standard scientific Python packages (`numpy`, `pandas`, `scipy`, `statsmodels`, `matplotlib`).

## Quick Install

```bash
pip install -r python/requirements.txt
```

## 5-Minute Walkthrough

Run the interactive example from the repository root:

```bash
python examples/quickstart_python.py
```

What you will learn in one run:
1. Create a rectangular agricultural grid (`create_field_grid`) and compare `CRD`, `RCBD`, `Latin Square`, and `Row-Column` F-square blocking shapes.
2. Simulate soil fertility gradients + `AR(1) x AR(1)` spatially correlated errors + random crop failure (`simulate_spatial_trial`).
3. Fit and compare `statsmodels` OLS, Block-OLS, `MixedLM` (REML), and spatial `GLS`.
4. Read and chart the exact R Monte Carlo benchmark CSV summaries (`results/suiteA_12x12_summary.csv`).

## Bridging R `AgriDesignBench` and Python

- **From R to Python (`reticulate`):** Generate combinatorial designs (like BIBD, Alpha-lattice, Jacobson-Matthews Latin Squares, or safeguarded `design_spatial_optimal`) in R and inspect or plot them cleanly in `pandas` / `matplotlib` / `seaborn`. See [cross_package_ecosystem.R](../examples/cross_package_ecosystem.R).
- **From Python to R (`rpy2`):** Call R's `AgriDesignBench::run_benchmark()` from Python workflows and load `bench$summary` directly as a `pandas.DataFrame`. See [r_python_bridge.py](../examples/r_python_bridge.py).
