"""
step02_plot_so_networks.py — N2/N3-separated propagation panels from the
rel-threshold travel analysis.

Panels per night (2 x 2):
    row N2 / row N3
    column g: scalp top view — dot size & colour = % of that stage's waves
              originating; line width = % of that stage's waves on the path
    column h: origin -> destination matrix aggregated to the six scalp
              regions shaded in panel g (Frontal / Central / Temporal L /
              Temporal R / Parietal / Occipital) — share of that stage's
              propagation links per region pair, values printed in the
              cells. The full 55 x 55 per-electrode matrix (paper_order)
              is still saved separately as source data / ED.

All quantities are % of the participant's anchors WITHIN that stage, then
averaged across participants (subject-equal weight). Within each night, the
N2 and N3 panels share one colour scale (dots, lines and matrix), so the
stages are directly comparable. Per-panel SVGs are also saved for figure
assembly.

Requires the per-stage npz fields (traj_N2/N3, origin_counts_N2/N3,
dists_N2/N3) — i.e. results produced by the updated step01_analyse_so_propagation.py into
so_travel_rel_results_stage/.

Usage:
  python step02_plot_so_networks.py --results so_travel_rel_results_stage \
      --out so_travel_rel_results_stage/panels_stage --exclude sub-009
"""

import argparse
import json
import os

import numpy as np

from step01_analyse_so_propagation import draw_top_view, paper_order, is_frontal
from analyse_slow_wave_involvement_and_travel import region_of

NIGHT_LABEL = {"night1": "Cued night (night 1)", "night2": "Undisturbed night (night 2)"}
STAGE_LABEL = {2: "N2", 3: "N3"}
STAGE_FIELD = {2: "N2", 3: "N3"}

# same grouping as draw_regions (panel g shading): temporal split L/R,
# everything else by region_of prefix
REGIONS = ["Frontal", "Central", "Temporal L", "Temporal R", "Parietal",
           "Occipital"]


def region_indices(ch_names, pos):
    """Map each channel index onto its region index (REGIONS)."""
    out = []
    for c in ch_names:
        reg = region_of(c)
        if reg == "Temporal":
            reg = "Temporal L" if pos[c][0] < 0 else "Temporal R"
        out.append(REGIONS.index(reg))
    return np.asarray(out)


def region_traj(traj, ridx):
    """Sum a 55x55 origin->destination count/percentage matrix into the
    6x6 region x region matrix."""
    n = len(REGIONS)
    R = np.zeros((n, n))
    for i in range(n):
        oi = np.where(ridx == i)[0]
        for j in range(n):
            oj = np.where(ridx == j)[0]
            R[i, j] = traj[np.ix_(oi, oj)].sum()
    return R


def draw_region_matrix(ax, R, vmax, title, annotate=True):
    """Origin -> destination matrix at scalp-region level (cells labelled)."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import PowerNorm
    n = len(REGIONS)
    # sqrt stretch: most cells sit well below the frontal->frontal maximum
    norm = PowerNorm(0.5, vmin=0, vmax=vmax)
    im = ax.imshow(R, cmap="viridis", interpolation="nearest", norm=norm)
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels(REGIONS, rotation=45, ha="right", fontsize=7.5)
    ax.set_yticklabels(REGIONS, fontsize=7.5)
    ax.set_xlabel("Destination", fontsize=8.5)
    ax.set_ylabel("Origin", fontsize=8.5)
    ax.set_xticks(np.arange(-0.5, n, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n, 1), minor=True)
    ax.grid(which="minor", color="white", lw=1.2)
    ax.tick_params(which="minor", length=0)
    if annotate:
        for i in range(n):
            for j in range(n):
                v = R[i, j]
                # viridis is dark at low / bright (yellow) at high values:
                # white text on the dark half, black on the bright half
                ax.text(j, i, "%.1f" % v, ha="center", va="center",
                        fontsize=7, fontweight="bold",
                        color="w" if norm(v) < 0.5 else "k")
    ax.set_title(title, fontsize=10)
    return im


def load_stage_group(results_dir, night, exclude):
    """Per-subject per-stage origin % and trajectory % + json metrics."""
    ndir = os.path.join(results_dir, night)
    subs = []
    origin_pct = {2: [], 3: []}
    traj_pct = {2: [], 3: []}
    region_share = {2: [], 3: []}      # % of the stage's propagation links
    region_per100 = {2: [], 3: []}     # propagation links per 100 waves
    metrics = []
    for f in sorted(os.listdir(ndir)):
        if not f.endswith("_reltravel.json"):
            continue
        sub = f.replace("_reltravel.json", "")
        if sub in exclude:
            continue
        with open(os.path.join(ndir, f)) as fh:
            r = json.load(fh)
        z = np.load(os.path.join(ndir, f.replace(".json", ".npz")),
                    allow_pickle=True)
        ch_names = [str(c) for c in z["ch_names"]]
        pos = {c: z["pos_mm"][i] for i, c in enumerate(ch_names)}
        ridx = region_indices(ch_names, pos)
        for s in (2, 3):
            n_s = r.get("n%d_anchors" % s, 0) or 0
            if n_s < 25:            # same minimum-event rule, per stage
                origin_pct[s].append(None)
                traj_pct[s].append(None)
                region_share[s].append(None)
                region_per100[s].append(None)
                continue
            origin_pct[s].append(z["origin_counts_%s" % STAGE_FIELD[s]]
                                 .astype(float) / n_s * 100.0)
            t = z["traj_%s" % STAGE_FIELD[s]].astype(float)
            traj_pct[s].append(t / n_s * 100.0)
            # region aggregation from the raw counts
            tot = t.sum()
            R = region_traj(t, ridx)
            region_share[s].append(R / tot * 100.0 if tot > 0 else None)
            region_per100[s].append(R / n_s * 100.0 if n_s else None)
        metrics.append(r)
        subs.append(sub)
    # group means over subjects with valid data per stage
    out = {}
    for s in (2, 3):
        o = [v for v in origin_pct[s] if v is not None]
        t = [v for v in traj_pct[s] if v is not None]
        rs = [v for v in region_share[s] if v is not None]
        rp = [v for v in region_per100[s] if v is not None]
        out[s] = {"n": len(o),
                  "origin": np.mean(o, axis=0) if o else None,
                  "traj": np.mean(t, axis=0) if t else None,
                  "region_share": np.mean(rs, axis=0) if rs else None,
                  "region_per100": np.mean(rp, axis=0) if rp else None}
    return out, metrics, ch_names, pos


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default="so_travel_rel_results_stage")
    ap.add_argument("--out", default="so_travel_rel_results_stage/panels_stage")
    ap.add_argument("--exclude", default="sub-009")
    ap.add_argument("--top-lines", type=int, default=150)
    ap.add_argument("--night", nargs="+", choices=["night1", "night2"], default=["night1", "night2"])
    args = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(args.out, exist_ok=True)
    plt.rcParams.update({"svg.fonttype": "path", "pdf.fonttype": 42,
                         "font.family": "DejaVu Sans", "savefig.dpi": 300})
    exclude = {s.strip() for s in args.exclude.split(",") if s.strip()}

    rows_csv = []
    region_csv = []
    for night in args.night:
        group, metrics, ch_names, pos = load_stage_group(args.results, night, exclude)
        order = paper_order(ch_names, pos)
        oi = [ch_names.index(c) for c in order]

        # ---- shared colour scales within the night ------------------------
        cmax = max(np.nanmax(group[s]["origin"]) for s in (2, 3))
        cmax_l = max(np.nanmax(group[s]["traj"]) for s in (2, 3))
        cmax_r = max(np.nanmax(group[s]["region_share"]) for s in (2, 3))

        fig, axes = plt.subplots(2, 2, figsize=(10.5, 11.0))
        fig.subplots_adjust(wspace=0.34, hspace=0.30)
        for r, s in enumerate((2, 3)):
            # column g: top view
            ax = axes[r, 0]
            draw_top_view(ax, group[s]["origin"], group[s]["traj"],
                          ch_names, pos,
                          "%s — %s: origins & propagation paths (g)"
                          % (STAGE_LABEL[s], NIGHT_LABEL[night]),
                          top_lines=args.top_lines, legend=(r == 1),
                          colorbar=True, cmax=cmax, cmax_l=cmax_l)
            # column h: origin -> destination matrix, region level
            ax = axes[r, 1]
            R = group[s]["region_share"]
            im = draw_region_matrix(
                ax, R, cmax_r,
                "%s — %s: origin $\\rightarrow$ destination by region (h)"
                % (STAGE_LABEL[s], NIGHT_LABEL[night]))
            cb = fig.colorbar(im, ax=ax, fraction=0.045)
            cb.set_label("% of propagation links", fontsize=8)

            # per-panel SVGs for figure assembly (night tag baked in)
            M = group[s]["traj"][np.ix_(oi, oi)]   # 55x55, paper order
            figp, axp = plt.subplots(figsize=(4.6, 4.8))
            draw_top_view(axp, group[s]["origin"], group[s]["traj"],
                          ch_names, pos,
                          "%s — %s" % (STAGE_LABEL[s], NIGHT_LABEL[night]),
                          top_lines=args.top_lines, legend=True,
                          colorbar=True, cmax=cmax, cmax_l=cmax_l)
            figp.savefig(os.path.join(args.out, "%s_%s_topview.svg" % (night, STAGE_LABEL[s])),
                         bbox_inches="tight")
            figp.savefig(os.path.join(args.out, "%s_%s_topview.png" % (night, STAGE_LABEL[s])),
                         bbox_inches="tight")
            plt.close(figp)

            figm, axm = plt.subplots(figsize=(5.0, 4.6))
            im = axm.imshow(M, cmap="viridis", interpolation="nearest",
                            vmin=0, vmax=cmax_l)
            axm.set_title("%s — %s (per-electrode, source data)"
                          % (STAGE_LABEL[s], NIGHT_LABEL[night]),
                          fontsize=10)
            axm.set_xticks([]); axm.set_yticks([])
            axm.text(-0.02, 0.5, "origin", rotation=90, va="center", ha="right",
                     transform=axm.transAxes, fontsize=8, color="gray")
            axm.text(0.5, -0.04, "destination", ha="center", va="top",
                     transform=axm.transAxes, fontsize=8, color="gray")
            cb = figm.colorbar(im, ax=axm, fraction=0.045)
            cb.set_label("% of stage waves / pair", fontsize=8)
            figm.savefig(os.path.join(args.out, "%s_%s_matrix.svg" % (night, STAGE_LABEL[s])),
                         bbox_inches="tight")
            figm.savefig(os.path.join(args.out, "%s_%s_matrix.png" % (night, STAGE_LABEL[s])),
                         bbox_inches="tight")
            plt.close(figm)

            # region-level per-panel (the new panel h)
            figr, axr = plt.subplots(figsize=(5.6, 5.0))
            im = draw_region_matrix(axr, R, cmax_r,
                                    "%s — %s" % (STAGE_LABEL[s], NIGHT_LABEL[night]))
            cb = figr.colorbar(im, ax=axr, fraction=0.045)
            cb.set_label("% of propagation links", fontsize=8)
            figr.savefig(os.path.join(args.out,
                                      "%s_%s_region_matrix.svg" % (night, STAGE_LABEL[s])),
                         bbox_inches="tight")
            figr.savefig(os.path.join(args.out,
                                      "%s_%s_region_matrix.png" % (night, STAGE_LABEL[s])),
                         bbox_inches="tight")
            plt.close(figr)

            # region matrix numbers -> CSV + console
            Rp = group[s]["region_per100"]
            for i, oreg in enumerate(REGIONS):
                for j, dreg in enumerate(REGIONS):
                    region_csv.append({
                        "night": night, "stage": STAGE_LABEL[s], "n": group[s]["n"],
                        "origin_region": oreg, "destination_region": dreg,
                        "share_of_links_pct": R[i, j],
                        "links_per_100_waves": Rp[i, j]})
            print("\n%s %s region matrix — %% of propagation links (n=%d):"
                  % (NIGHT_LABEL[night], STAGE_LABEL[s], group[s]["n"]))
            print("origin\\dest  " + "  ".join("%9s" % d[:9] for d in REGIONS))
            for i, oreg in enumerate(REGIONS):
                print("%11s  " % oreg[:11]
                      + "  ".join("%9.2f" % R[i, j] for j in range(len(REGIONS))))

        out_path = os.path.join(args.out, "%s_stage_gh" % night)
        fig.savefig(out_path + ".png", bbox_inches="tight")
        fig.savefig(out_path + ".svg", bbox_inches="tight")
        plt.close(fig)
        print("saved:", out_path + ".png/.svg (+ per-panel SVGs)")

        # ---- per-stage metrics table ---------------------------------------
        from scipy.stats import wilcoxon
        import pandas as pd
        mdf = pd.DataFrame(metrics)
        for s in (2, 3):
            rows_csv.append({
                "night": night, "stage": STAGE_LABEL[s],
                "n": group[s]["n"],
                "anchors_per_subj_mean":
                    mdf["n%d_anchors" % s].dropna().mean(),
                "involvement_pct": mdf["mean_inv_pct_%s" % STAGE_FIELD[s]].dropna().mean(),
                "involvement_pct_SD": mdf["mean_inv_pct_%s" % STAGE_FIELD[s]].dropna().std(),
                "global_pct": mdf["global_pct_%s" % STAGE_FIELD[s]].dropna().mean(),
                "distance_mm": mdf["mean_dist_mm_%s" % STAGE_FIELD[s]].dropna().mean(),
                "distance_mm_SD": mdf["mean_dist_mm_%s" % STAGE_FIELD[s]].dropna().std(),
                "frontal_origin_pct":
                    mdf["frontal_origin_pct_%s" % STAGE_FIELD[s]].dropna().mean(),
                "frontal_origin_pct_SD":
                    mdf["frontal_origin_pct_%s" % STAGE_FIELD[s]].dropna().std(),
            })
        # paired N2 vs N3 tests
        for col, tag in (("mean_inv_pct", "involvement"),
                         ("mean_dist_mm", "distance"),
                         ("frontal_origin_pct", "frontal_origin")):
            a = mdf.set_index("sub")["%s_N2" % col].dropna()
            b = mdf.set_index("sub")["%s_N3" % col].dropna()
            common = a.index.intersection(b.index)
            if len(common) >= 5:
                _, p = wilcoxon(a[common], b[common])
                print("%s %s: N2 vs N3 Wilcoxon p=%.3g (n=%d)"
                      % (night, tag, p, len(common)))

    import pandas as pd
    tab = pd.DataFrame(rows_csv)
    tab.to_csv(os.path.join(args.out, "stage_travel_metrics.csv"),
               index=False, encoding="utf-8-sig")
    print()
    print(tab.round(2).to_string(index=False))
    print("\nsaved:", os.path.join(args.out, "stage_travel_metrics.csv"))

    rtab = pd.DataFrame(region_csv)
    rtab.to_csv(os.path.join(args.out, "region_travel_matrix.csv"),
                index=False, encoding="utf-8-sig")
    print("saved:", os.path.join(args.out, "region_travel_matrix.csv"))


if __name__ == "__main__":
    main()
