from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, t

root = Path(__file__).resolve().parent
data = pd.read_csv(root / "Fig4i.csv")
fig, ax = plt.subplots(figsize=(4, 3.6))
for pos, (stage, colour) in enumerate([("N2", "#58a5d7"), ("N3", "#e96671")]):
    rows = data.loc[data.stage == stage, ["global_pct", "dist_mm"]].dropna()
    x, y = rows.to_numpy().T
    fit = np.poly1d(np.polyfit(x, y, 1))
    grid = np.linspace(x.min(), x.max(), 150)
    sd = np.sqrt(np.sum((y-fit(x))**2) / (len(x)-2))
    margin = t.ppf(.975, len(x)-2) * sd * np.sqrt(1/len(x) + (grid-x.mean())**2 / np.sum((x-x.mean())**2))
    r, p = pearsonr(x, y)
    stars = "***" if p < .001 else "**" if p < .01 else "*" if p < .05 else ""
    ax.scatter(x, y, s=9, color=colour, alpha=.8)
    ax.fill_between(grid, fit(grid)-margin, fit(grid)+margin, color=colour, alpha=.15)
    ax.plot(grid, fit(grid), color=colour)
    ax.text(.98, .05+.08*pos, f"{stage}: r = {r:.2f}{stars}", color=colour, ha="right", transform=ax.transAxes)
    print(f"{stage}: n={len(x)}, r={r:.6f}, p={p:.6g}")
ax.set(xlabel="Global SOs (%)", ylabel="SO propagation distance (mm)", title="Undisturbed night")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
for ext in ("svg", "png"):
    fig.savefig(root / f"Fig4i.{ext}", dpi=300)
