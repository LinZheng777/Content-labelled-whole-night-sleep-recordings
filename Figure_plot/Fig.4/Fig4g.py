"""Plot the undisturbed-night stage comparison from the adjacent CSV."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.stats import ttest_rel
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output-dir", type=Path, default=root)
args = parser.parse_args()
data = pd.read_csv(root / "Fig4g.csv")
metric = "dist_mm"
fig, ax = plt.subplots(figsize=(3.3, 4))
rng = np.random.default_rng(7)
for i, (stage, colour) in enumerate(zip(("N2", "N3"), ("#64AAD2", "#C85055"))):
    values = data.loc[data.stage.eq(stage), metric].dropna().to_numpy()
    ax.scatter(i + rng.uniform(-.13, .13, len(values)), values,
               s=16, color=colour, alpha=.65, linewidths=0)
    ax.errorbar(i + .22, values.mean(), yerr=values.std(ddof=1)/np.sqrt(len(values)),
                fmt="_", color="black", capsize=3)
    print(f"{stage}: n={len(values)}, mean={values.mean():.4f}")
paired = data.pivot(index="subjects", columns="stage", values=metric).dropna()
result = ttest_rel(paired.N3, paired.N2)
print(f"Paired n={len(paired)}, t={result.statistic:.4f}, p={result.pvalue:.6g}")
stars = "***" if result.pvalue < .001 else "**" if result.pvalue < .01 else "*" if result.pvalue < .05 else "ns"
ax.plot([0, 1], [.98, .98], transform=ax.get_xaxis_transform(), color="black", lw=.8)
ax.text(.5, .985, stars, transform=ax.get_xaxis_transform(), ha="center")
ax.margins(y=.12)
ax.set_xticks([0, 1], ["N2", "N3"])
ax.set_ylabel("SO propagation distance (mm)")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
args.output_dir.mkdir(parents=True, exist_ok=True)
for ext in ("svg", "png"):
    fig.savefig(args.output_dir / f"Fig4g.{ext}", dpi=300)
