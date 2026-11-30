"""Generate Figure 5e from the four second-night CSV files beside this script."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import rankdata
from sklearn.cross_decomposition import CCA
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parent
N_PERM = 10000

def read_table(stage, side):
    table = pd.read_csv(ROOT / f"Fig5_second_{stage}_{side}.csv").set_index(
        "subjects", drop=False, verify_integrity=True)
    return table.loc[table.isna().mean(axis=1) <= 0.5]

def pc_scores(table):
    features = table.drop(columns=["subjects", "age", "gender"])
    features = features.fillna(features.groupby(table["age"]).transform("mean"))
    return PCA(n_components=5).fit_transform(StandardScaler().fit_transform(features))

def mode_correlations(u, v):
    # Pearson correlation of average ranks equals Spearman correlation.
    x = rankdata(u, axis=0)
    y = rankdata(v, axis=0)
    x -= x.mean(axis=0)
    y -= y.mean(axis=0)
    return (x*y).sum(axis=0) / np.sqrt((x*x).sum(axis=0)*(y*y).sum(axis=0))

def draw_stage(stage, colour, null_ax, scatter_ax):
    obj = read_table(stage, "objective")
    sub = read_table(stage, "subjective")
    sub = sub.loc[:, sub.eq(0).mean() <= 1/3]
    ids = sub.index.intersection(obj.index, sort=False)
    x, y = pc_scores(obj.loc[ids]), pc_scores(sub.loc[ids])
    u, v = CCA(n_components=5, scale=False).fit_transform(x, y)
    obs = mode_correlations(u, v)
    rng = np.random.RandomState(42)
    null = np.empty((N_PERM, 5))
    for i in range(N_PERM):
        xp, yp = x[rng.permutation(len(x))], y[rng.permutation(len(y))]
        pu, pv = CCA(n_components=5, scale=False, max_iter=1000).fit_transform(xp, yp)
        null[i] = mode_correlations(pu, pv)
    p = (1 + (null >= obs).sum(axis=0)) / (1 + N_PERM)
    modes = np.arange(1, 6)
    null_ax.fill_between(modes, *np.percentile(null, [5, 95], axis=0), color="0.88")
    null_ax.plot(modes, obs, "o-", color=colour)
    null_ax.set(xlabel="CCA mode", ylabel="Spearman correlation", xticks=modes, title=stage)
    sns.regplot(x=u[:, 0], y=v[:, 0], ax=scatter_ax, color=colour, seed=42,
                scatter_kws={"s": 16, "alpha": .65})
    scatter_ax.set(xlabel="Objective score (U1)", ylabel="Subjective score (V1)",
                   title=f"{stage}: ρ = {obs[0]:.2f}, p = {p[0]:.4f}")
    print(f"{stage}: n={len(ids)}, rho={obs[0]:.5f}, permutation p={p[0]:.5f}")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT)
    output = parser.parse_args().output_dir
    output.mkdir(parents=True, exist_ok=True)
    plt.rcParams["svg.fonttype"] = "none"
    fig, axes = plt.subplots(2, 2, figsize=(7, 6), constrained_layout=True)
    for stage, colour, row in zip(["N3", "N2"], ["#d46a6a", "#59a6db"], axes):
        draw_stage(stage, colour, *row)
    fig.suptitle("Undisturbed night")
    for ext in ("svg", "png"):
        fig.savefig(output / f"Fig5e.{ext}", dpi=300)
    plt.close(fig)

if __name__ == "__main__":
    main()
