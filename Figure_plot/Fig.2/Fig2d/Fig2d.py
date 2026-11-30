"""Draw Fig. 2d using raw Spearman statistics and natural-log TST axes."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
data = pd.read_csv(root / "Fig2d.csv")
data["subjects"] = pd.to_numeric(data["subjects"].astype(str).str.removeprefix("sub-"))
data = data[data.subjects.between(1, 135)].drop_duplicates("subjects").sort_values("subjects")
pairs = [
    ("_scale", "", "Self-report", "EEG"),
    ("_scale", "_watch", "Self-report", "Actigraphy"),
    ("_watch", "", "Actigraphy", "EEG"),
]
rows = []
plot_data = []
for left, right, xlabel, ylabel in pairs:
    raw = data[["TST" + left, "TST" + right]].apply(pd.to_numeric, errors="coerce")
    raw = raw.replace([np.inf, -np.inf], np.nan).dropna()
    if (raw <= 0).any().any():
        raise ValueError("TST must be positive for natural-log plotting.")
    rho, p = spearmanr(raw.iloc[:, 0], raw.iloc[:, 1])
    rows.append(("TST", xlabel, ylabel, len(raw), rho, p))
    plot_data.append(np.log(raw.to_numpy()))
stats = pd.DataFrame(rows, columns=["metric", "x", "y", "n", "rho", "p"])
# Apply BH correction to the three TST comparisons in this dataset.
p = stats.p.to_numpy()
order = np.argsort(p)
q = np.empty_like(p)
q[order] = np.minimum(1, np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p)+1))[::-1])[::-1])
stats["p_FDR"] = q
stats.to_csv(root / "Fig2d_raw_spearman.csv", index=False)

plt.rcParams.update({"svg.fonttype": "none", "font.family": "Arial", "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(1, 3, figsize=(11, 3.5), layout="constrained")
rng = np.random.default_rng(42)
for ax, xy, row in zip(axes, plot_data, stats.itertuples()):
    x, y = xy.T
    grid = np.linspace(x.min(), x.max(), 100)
    sampled = rng.integers(len(x), size=(1000, len(x)))
    lines = np.array([np.polyval(np.polyfit(x[i], y[i], 1), grid) for i in sampled])
    low, high = np.percentile(lines, [2.5, 97.5], axis=0)
    ax.fill_between(grid, low, high, color="0.85")
    ax.plot(grid, np.polyval(np.polyfit(x, y, 1), grid), color="black", lw=1.2)
    ax.scatter(x, y, s=12, color="#493f3d", alpha=.85)
    stars = "***" if row.p_FDR < .001 else "**" if row.p_FDR < .01 else "*" if row.p_FDR < .05 else ""
    ax.text(.97, .97, f"r_s = {row.rho:.2f}{stars}", transform=ax.transAxes, ha="right", va="top")
    ax.set(title=f"{row.x} vs {row.y}", xlabel=f"{row.x} TST (ln min)", ylabel=f"{row.y} TST (ln min)")
for ext in ("svg", "png"):
    fig.savefig(root / f"Fig2d_TST_ln.{ext}", dpi=300)
print(stats.to_string(index=False))


