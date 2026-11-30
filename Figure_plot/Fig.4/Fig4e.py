"""Plot second-night scalp maps from the adjacent group-average MAT file."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import griddata
from scipy.io import loadmat

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output-dir", type=Path, default=root)
args = parser.parse_args()
data = loadmat(root / "Fig4e.mat", simplify_cells=True)
locations = data["locs_to_plot"]
theta = np.deg2rad([location["theta"] for location in locations])
radius = np.array([location["radius"] for location in locations])
# EEGLAB polar coordinates, with the nose displayed at the top.
x = radius * np.sin(theta)
y = radius * np.cos(theta)
head_radius = max(.5, radius.max()) * 1.02
grid = np.linspace(-head_radius, head_radius, 200)
xx, yy = np.meshgrid(grid, grid)

fig, axes = plt.subplots(2, 2, figsize=(6, 5), layout="constrained")
panels = [(f'mean_{kind}_{stage}', f'{kind} SOs: {stage}') for kind in ('Local', 'Global') for stage in ('N2', 'N3')]
for ax, (field, title) in zip(np.ravel(axes), panels):
    values = np.asarray(data[field]).ravel()
    z = griddata((x, y), values, (xx, yy), method="linear")
    nearest = griddata((x, y), values, (xx, yy), method="nearest")
    z = np.where(np.isfinite(z), z, nearest)
    z[xx**2 + yy**2 > head_radius**2] = np.nan
    vmax = values.max()
    image = ax.pcolormesh(xx, yy, z, cmap="viridis", vmin=0, vmax=vmax, shading="auto")
    ax.add_patch(plt.Circle((0, 0), head_radius, fill=False, color="black"))
    ax.plot([-.08, 0, .08], [head_radius*.99, head_radius*1.13, head_radius*.99], color="black")
    ax.scatter(x, y, s=3, c="black")
    ax.set(aspect="equal", title=title)
    ax.set_axis_off()
    fig.colorbar(image, ax=ax, label="SO participation (%)", shrink=.75)
fig.suptitle(f"Undisturbed night (n = {int(data['num_subs'])})")
args.output_dir.mkdir(parents=True, exist_ok=True)
for ext in ("svg", "png"):
    fig.savefig(args.output_dir / f"Fig4e.{ext}", dpi=300)

