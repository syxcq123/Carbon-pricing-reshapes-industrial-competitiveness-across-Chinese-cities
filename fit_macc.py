"""Fit the nine marginal abatement cost curves (MACCs) in Supplementary Figure S2.

Input: the FigS2 worksheet in Source_Data_Figures.xlsx, distributed with
the article's source data. Keep the workbook beside this script or supply
its path as the first argument.

    python -m pip install numpy pandas openpyxl scipy matplotlib
    python fit_macc.py
    python fit_macc.py Source_Data_Figures.xlsx --figure --out-dir results

MACC_results.xlsx contains the fitted coefficients and R-squared values
(Fits), plus the 200 points sampled along each fitted curve (Curves).
The optional --figure switch also saves Figure_S2.png. Outputs default to
the current working directory. Matplotlib is only needed for --figure.

Here x is emission mitigation in percentage points (0 to 100) and y is
marginal abatement cost in RMB per tonne of CO2. These nine fits reproduce
Figure S2. This script does not calibrate the 42-sector MRIO model.

Tested with Python 3.14.3, NumPy 2.4.2, pandas 3.0.0, openpyxl 3.1.5,
SciPy 1.18.1 and Matplotlib 3.10.8.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

# Keep the original English sector names and panel order used in the SI.
PANELS = [
    ("Agriculture", 23), ("Petroleum", 15), ("Cement", 17),
    ("Steel", 72), ("Industry", 14), ("Power", 12),
    ("Construction", 21), ("Transportation", 11), ("Service", 23),
]


def power_func(x, a, b):
    return a * np.power(x, b)


def log_func(x, a, b):
    return a * np.log(x + 1e-6) + b


def quad_func(x, a, b, c):
    return a * x**2 + b * x + c


def fit(sector, x, y):
    # The original model fixes a power function for Petroleum. Other sectors take
    # whichever of the three original functions has the largest in-sample R².
    functions = (power_func,) if sector == "Petroleum" else (power_func, log_func, quad_func)
    candidates = []
    for fn in functions:
        params, _ = curve_fit(fn, x, y, maxfev=10000)
        r2 = 1 - np.sum((y-fn(x, *params))**2) / np.sum((y-y.mean())**2)
        candidates.append((r2, fn, params))
    return max(candidates, key=lambda result: result[0])


def coefficient(value):
    return f"{value:.2e}" if 0 < abs(value) < 0.01 else f"{value:.2f}"


def signed(value):
    return ("-" if value < 0 else "+") + coefficient(abs(value))


def equation(fn, params):
    a, b = params[:2]
    if fn is power_func:
        return f"y={coefficient(a)}·x^{coefficient(b)}"
    if fn is quad_func:
        return f"y={coefficient(a)}·x²{signed(b)}·x{signed(params[2])}"
    return f"y={coefficient(a)}·ln(x){signed(b)}"


def read_series(workbook):
    data = pd.read_excel(workbook, sheet_name="FigS2", engine="openpyxl")
    if len(data) != 208 or data.duplicated(["Sector", "Point ID"]).any():
        raise ValueError("Check the number or IDs of the FigS2 points.")
    models = {
        power_func: ("Power", "y = a * x^b"),
        log_func: ("Logarithmic", "y = a * ln(x + 1e-6) + b"),
        quad_func: ("Quadratic", "y = a * x^2 + b * x + c"),
    }
    series, fits, curves = [], [], []
    for sector, n in PANELS:
        df = data.loc[data["Sector"] == sector].sort_values("Point ID")
        x = df["Emission mitigation (%)"].to_numpy(float)
        y = df["Marginal abatement cost (RMB/t CO₂)"].to_numpy(float)
        if (df["Point ID"].tolist() != list(range(1, n+1))
                or not np.isfinite([x, y]).all() or x.min() < 0 or x.max() > 100.000001):
            raise ValueError(f"Invalid points for {sector}.")
        r2, fn, params = fit(sector, x, y)
        grid = np.linspace(x.min(), x.max(), 200)
        fitted = fn(grid, *params)
        series.append((sector, x, y, grid, fitted, equation(fn, params), r2))
        model, expression = models[fn]
        fits.append({
            "Sector": sector, "Observations": n, "Model": model,
            "Equation": expression, "a": params[0], "b": params[1],
            "c": params[2] if len(params) == 3 else None, "R2": r2,
        })
        curves.append(pd.DataFrame({
            "Sector": sector,
            "Emission mitigation (%)": grid,
            "Fitted marginal abatement cost (RMB/t CO2)": fitted,
        }))
        print(f"{sector:18s} n={n:2d}  {fn.__name__:11s} R2={r2:.6f}")
    return series, pd.DataFrame(fits), pd.concat(curves, ignore_index=True)


def draw(series):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Match the original SI panel geometry and typography before high-resolution export.
    plt.rcParams.update({"font.family": ["Times New Roman", "DejaVu Serif"],
                         "font.size": 16, "axes.unicode_minus": True})
    fig, axes = plt.subplots(3, 3, figsize=(15, 12), dpi=100)
    for ax, (name, x, y, grid, line, formula, r2) in zip(axes.flat, series):
        points = ax.scatter(x, y, color="blue", s=30, label="Input points")
        curve, = ax.plot(grid, line, color="red", label="Fitted curve")
        ax.set_title(name)
        # Leave the upper-right data points clear in all nine panels.
        ax.annotate(f"{formula}\nR²={r2:.3f}", xy=(0.72, 0.95),
                    xycoords="axes fraction", fontsize=10, ha="right", va="top")
        ax.set_xlabel("Emission mitigation degree (%)")
        ax.set_ylabel("Marginal abatement cost (RMB/t)")
        if ax is axes[0, 0]:
            ax.legend(handles=[points, curve], loc="lower right", frameon=False)
    fig.tight_layout()
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("workbook", nargs="?", type=Path, help="Source workbook containing FigS2")
    parser.add_argument("--figure", action="store_true", help="Also reproduce Supplementary Figure S2")
    parser.add_argument("--out-dir", type=Path, default=Path.cwd(), help="Directory for generated files")
    args = parser.parse_args()
    workbook = args.workbook
    if workbook is None:
        here = Path(__file__).resolve().parent
        locations = [here, Path.cwd(), here.parent]
        workbook = next((p / "Source_Data_Figures.xlsx" for p in locations
                         if (p / "Source_Data_Figures.xlsx").is_file()), None)
    if workbook is None or not workbook.is_file():
        parser.error("Provide the path to Source_Data_Figures.xlsx containing the FigS2 worksheet.")
    results = args.out_dir / "MACC_results.xlsx"
    if workbook.resolve() == results.resolve():
        parser.error("Choose a separate output directory to protect the input workbook.")
    series, fits, curves = read_series(workbook)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(results, engine="openpyxl") as writer:
        for sheet, frame in (("Fits", fits), ("Curves", curves)):
            frame.to_excel(writer, sheet_name=sheet, index=False, freeze_panes=(1, 1))
            ws = writer.sheets[sheet]
            ws.auto_filter.ref = ws.dimensions
            for col in ws.columns:
                ws.column_dimensions[col[0].column_letter].width = max(
                    14, max(len(str(cell.value)) for cell in col) + 3
                )
    print(results)
    if args.figure:
        figure = draw(series)
        output = args.out_dir / "Figure_S2.png"
        figure.savefig(output, dpi=400, facecolor="white")
        import matplotlib.pyplot as plt
        plt.close(figure)
        print(output)


if __name__ == "__main__":
    main()
