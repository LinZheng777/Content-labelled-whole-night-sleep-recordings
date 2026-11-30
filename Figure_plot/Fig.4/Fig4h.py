"""Plot the undisturbed-night N2 and N3 SO networks from Fig4h.csv."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def region_of(name):
    u = name.upper()
    for pref, reg in [("FC", "Central"), ("CP", "Parietal"), ("FT", "Temporal"),
                      ("FP", "Frontal"), ("AF", "Frontal"), ("PO", "Occipital")]:
        if u.startswith(pref):
            return reg
    return {"F": "Frontal", "C": "Central", "T": "Temporal",
            "P": "Parietal", "O": "Occipital"}.get(u[0], "Other")

REGION_STYLE = {  # (light fill, label colour)
    "Frontal": ("#F8D2D2", "#A05252"),
    "Central": ("#FBE6CF", "#A8713B"),
    "Temporal": ("#D4E6F7", "#3C79C4"),
    "Parietal": ("#DFF0D8", "#5B8F4E"),
    "Occipital": ("#EBDDF5", "#8A5BA8"),
}

def draw_regions(ax, ch_names, pos):
    """Shade and label scalp regions (frontal/central/temporal/parietal/occipital).

    Regions with >= 3 electrodes get a convex-hull patch; sparse regions
    (e.g. temporal with only FT7/T7 per side) get a capsule around the
    electrodes instead. Shading is drawn BELOW the trajectory lines (data
    on top) with a thin region outline above them, so regions stay
    delineated even where trajectory lines are dense (e.g. frontal).
    """
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle
    from scipy.spatial import ConvexHull
    groups = {}
    for c in ch_names:
        reg = region_of(c)
        key = reg if reg != "Temporal" else ("Temporal L" if pos[c][0] < 0 else "Temporal R")
        groups.setdefault(key, []).append(c)
    pad = 11.0  # mm, capsule padding for sparse regions

    def add_region_patch(verts, base):
        ax.add_patch(plt.Polygon(verts, closed=True, facecolor=REGION_STYLE[base][0],
                                 alpha=0.45, edgecolor="none", zorder=1.2))
        # thin region outline (annotation layer, above the lines)
        ax.add_patch(plt.Polygon(verts, closed=True, facecolor="none",
                                 edgecolor=REGION_STYLE[base][1], alpha=0.45,
                                 lw=0.7, zorder=2.7))

    def add_region_label(ctr, key, base):
        ax.text(ctr[0], ctr[1], key, fontsize=6.5, ha="center", va="center",
                color=REGION_STYLE[base][1], zorder=6,
                bbox={"boxstyle": "round,pad=0.15", "facecolor": "white",
                      "alpha": 0.7, "edgecolor": "none"})

    for key, chs in groups.items():
        P = np.array([pos[c][:2] for c in chs])
        base = key.split()[0]
        if len(P) >= 3:
            hull = ConvexHull(P)
            verts = P[hull.vertices]
        elif len(P) == 2:
            d = P[1] - P[0]
            L = float(np.hypot(*d))
            u = d / L
            v = np.array([-u[1], u[0]])
            verts = np.array([P[0] - u * pad + v * pad, P[1] + u * pad + v * pad,
                              P[1] + u * pad - v * pad, P[0] - u * pad - v * pad])
        elif len(P) == 1:
            ctr = P[0]
            ax.add_patch(Circle(ctr, pad, facecolor=REGION_STYLE[base][0],
                                alpha=0.45, edgecolor="none", zorder=1.2))
            ax.add_patch(Circle(ctr, pad, facecolor="none",
                                edgecolor=REGION_STYLE[base][1], alpha=0.45,
                                lw=0.7, zorder=2.7))
            ax.text(ctr[0], ctr[1] + pad + 4, key, fontsize=6.5, ha="center",
                    va="center", color=REGION_STYLE[base][1], zorder=6,
                    bbox={"boxstyle": "round,pad=0.15", "facecolor": "white",
                          "alpha": 0.7, "edgecolor": "none"})
            continue
        else:
            continue
        add_region_patch(verts, base)
        add_region_label(P.mean(axis=0), key, base)

def draw_top_view(ax, origin_pct, traj_pct, ch_names, pos, title, top_lines=150,
                  legend=True, colorbar=True, cmax=None, cmax_l=None):
    """Draw the scalp top view on an existing axes. cmax / cmax_l allow a
    shared dot / line scale across panels (default: each panel's own max)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Circle, Arc
    import matplotlib.cm as cm

    P = np.stack([pos[c] for c in ch_names])
    x, y = P[:, 0], P[:, 1]
    if cmax is None:
        cmax = origin_pct.max()
    cmap = plt.get_cmap("viridis")
    norm = plt.Normalize(0, cmax)
    ecol = [cmap(norm(v)) for v in origin_pct]

    r_head = float(np.sqrt(x ** 2 + y ** 2).max()) * 1.04
    ax.add_patch(Circle((0, 0), r_head, fill=False, color="0.35", lw=1.3, zorder=1))
    nw = r_head * 0.16
    ax.plot([-nw, 0, nw], [r_head * 0.985, r_head * 1.14, r_head * 0.985],
            color="0.35", lw=1.3, zorder=1)
    for sgn in (-1, 1):
        ax.add_patch(Arc((sgn * r_head, 0), r_head * 0.18, r_head * 0.34,
                         theta1=90 if sgn < 0 else -90,
                         theta2=270 if sgn < 0 else 90,
                         color="0.35", lw=1.3, zorder=1))

    draw_regions(ax, ch_names, pos)
    pairs = [(i, j, traj_pct[i, j]) for i in range(len(ch_names))
             for j in range(len(ch_names)) if i != j and traj_pct[i, j] > 0]
    pairs.sort(key=lambda t: -t[2])
    if cmax_l is None:
        cmax_l = pairs[0][2] if pairs else 1
    for i, j, v in pairs[:top_lines]:
        ax.plot([x[i], x[j]], [y[i], y[j]], color=ecol[i],
                lw=0.25 + 1.4 * (v / cmax_l) ** 0.8,
                alpha=0.25 + 0.6 * (v / cmax_l) ** 0.8,
                zorder=2, solid_capstyle="round")
    ax.scatter(x, y, s=5 + 55 * (origin_pct / cmax) ** 1.2, c=ecol,
               edgecolor="k", lw=0.4, zorder=5)

    ax.text(0, r_head * 1.26, "front", ha="center", fontsize=7.5, color="0.3")
    ax.text(-r_head * 1.16, 0, "L", ha="center", va="center", fontsize=8, color="0.3")
    ax.text(r_head * 1.16, 0, "R", ha="center", va="center", fontsize=8, color="0.3")
    ax.plot([r_head * 0.45, r_head * 0.45 + 50], [-r_head * 1.06, -r_head * 1.06],
            color="k", lw=1.5, zorder=5)
    ax.text(r_head * 0.45 + 25, -r_head * 0.99, "50 mm", ha="center",
            va="bottom", fontsize=7)

    if legend:
        handles = [
            Line2D([], [], marker="o", ls="", markerfacecolor="0.6",
                   markeredgecolor="k", markersize=5,
                   label="dot: size & colour = % waves originating"),
            Line2D([], [], color="0.5", lw=1.8,
                   label="line: width = % waves on path"),
        ]
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.02),
                  fontsize=6, frameon=False)
    if colorbar:
        sm = cm.ScalarMappable(norm=norm, cmap=cmap)
        cb = plt.colorbar(sm, ax=ax, shrink=0.6, pad=0.04)
        cb.set_label("% of waves originating", fontsize=7.5)
        cb.ax.tick_params(labelsize=7)

    ax.set_aspect("equal")
    ax.set_xlim(-r_head * 1.28, r_head * 1.28)
    ax.set_ylim(-r_head * 1.28, r_head * 1.34)
    ax.axis("off")
    ax.set_title(title, fontsize=9)


def main():
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=root)
    args = parser.parse_args()
    data = pd.read_csv(root / "Fig4h.csv")
    stages = {stage: data.loc[data.stage.eq(stage)].set_index("channel")
              for stage in ("N2", "N3")}
    channels = list(stages["N2"].index)
    positions = stages["N2"][["x_mm", "y_mm"]].apply(tuple, axis=1).to_dict()
    matrices = {stage: table.loc[channels, [f"to_{ch}" for ch in channels]].to_numpy()
                for stage, table in stages.items()}
    cmax = data.origin_pct.max()
    link_max = max(matrix.max() for matrix in matrices.values())
    plt.rcParams["svg.fonttype"] = "none"
    fig, axes = plt.subplots(1, 2, figsize=(8.5, 4.5), layout="constrained")
    for ax, (stage, table) in zip(axes, stages.items()):
        draw_top_view(ax, table.loc[channels, "origin_pct"].to_numpy(),
                      matrices[stage], channels, positions, f"{stage} Stage",
                      legend=False, colorbar=False, cmax=cmax, cmax_l=link_max)
    fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(0, cmax), cmap="viridis"),
                 ax=axes, shrink=.65, label="Waves originating (%)")
    fig.suptitle("Spatial propagation networks of SOs")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("svg", "png"):
        fig.savefig(args.output_dir / f"Fig4h.{ext}", dpi=300)


if __name__ == "__main__":
    main()
