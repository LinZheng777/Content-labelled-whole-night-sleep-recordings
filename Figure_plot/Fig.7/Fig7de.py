"""Plot cue-locked scalp-average TFRs and band responses from paired participant maps."""
import os
import re

import numpy as np
import pandas as pd

DATA = os.path.dirname(os.path.abspath(__file__))
OUT = DATA

SO_BAND = (1.0, 4.0)
SP_BAND = (10.0, 16.0)
SO_WIN = (0.0, 1.5)          # response window for the SO band
SP_WIN = (0.5, 2.5)          # response window for the spindle band
CUE_T0 = 0.0
COL_NREM = "#4EA0D2"
COL_REM = "#CA565C"

PARULA_ANCHORS = [
    (0.2081, 0.1663, 0.5292), (0.2116, 0.3616, 0.7805),
    (0.2539, 0.5314, 0.7688), (0.3037, 0.6609, 0.6884),
    (0.3878, 0.7715, 0.5484), (0.5521, 0.8514, 0.3416),
    (0.7696, 0.8921, 0.2315), (0.9763, 0.9831, 0.0538)]
BANDS = [("SO", SO_BAND, SO_WIN), ("Spindle", SP_BAND, SP_WIN)]
FREQS = np.arange(1.0, 31.0, 1.0)

def parula():
    import matplotlib.colors as mc
    return mc.LinearSegmentedColormap.from_list("parula", PARULA_ANCHORS)


def band_curves(D, f0, f1):
    """{cond: (n_sub, n_time)} band z time course (channel-averaged)."""
    fm = (FREQS >= f0) & (FREQS <= f1)
    return {c: D[c]["chan_avg"][:, fm, :].mean(axis=1)
            for c in ("NREM", "REM")}


def fmt_p(p):
    return "p < 0.001" if p < 0.001 else "p = %.3f" % p


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mne.stats import permutation_cluster_1samp_test
    from scipy.stats import ttest_1samp, ttest_rel

    os.makedirs(OUT, exist_ok=True)
    plt.rcParams.update({"svg.fonttype": "none", "font.family": "Arial",
                         "savefig.dpi": 300})
    with np.load(os.path.join(DATA, "Fig7de.npz")) as data:
        time = data["time"]
        np.testing.assert_array_equal(data["frequency"], FREQS)
        D = {c: {"subs": data["subjects"].tolist(), "chan_avg": data[c]} for c in ("NREM", "REM")}
    stats_rows = []
    grp = {c: D[c]["chan_avg"].mean(axis=0) for c in ("NREM", "REM")}
    vmax = max(np.abs(grp[c]).max() for c in ("NREM", "REM"))
    vmax = float(np.ceil(vmax))

    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.4))
    for k, cond in enumerate(("NREM", "REM")):
        ax = axes[k]
        im = ax.pcolormesh(time, FREQS, grp[cond], cmap="RdBu_r",
                           vmin=-vmax, vmax=vmax, shading="auto")
        ax.axvline(CUE_T0, color="k", ls="--", lw=0.9)
        ax.set_title("%s (n = %d)" % (cond, len(D[cond]["subs"])),
                     fontsize=11)
        ax.set_xlabel("Time from cue onset (s)", fontsize=10)
        ax.set_ylim(1, 30)
        if k == 0:
            ax.set_ylabel("Frequency (Hz)", fontsize=10)
        ax.tick_params(labelsize=9)
        cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.02)
        cb.set_label("Standardised power (z)", fontsize=8)
        cb.ax.tick_params(labelsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "Fig7d" + ".png"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, "Fig7d" + ".svg"), bbox_inches="tight")
    plt.close(fig)
    print("saved panel1_tfr%s (symmetric |z| max = %.1f)" % ("", vmax))

    # ------------------------------------------------------------------ p2
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.4), sharey=True)
    post = (time >= 0) & (time <= min(6.0, 4))
    # pass 1: curves, cluster tests, window stats (no bars yet — the shared
    # y-limit must be final before bar positions are computed)
    panels = []
    for k, (bname, (f0, f1), (w0, w1)) in enumerate(BANDS):
        ax = axes[k]
        cur = band_curves(D, f0, f1)
        sig = {}
        for cond, col in (("NREM", COL_NREM), ("REM", COL_REM)):
            m = cur[cond].mean(axis=0)
            h = 1.96 * cur[cond].std(axis=0, ddof=1) / np.sqrt(len(cur[cond]))
            ax.plot(time, m, color=col, lw=1.6,
                    label="%s (n = %d)" % (cond, len(cur[cond])))
            ax.fill_between(time, m - h, m + h, color=col, alpha=0.18, lw=0)
            try:
                _, clusters, pvals, _ = permutation_cluster_1samp_test(
                    cur[cond][:, post], n_permutations=5000, seed=7,
                    tail=1, verbose=False)
                sig[cond] = [(time[post][cl], pv) for cl, pv
                             in zip(clusters, pvals) if pv < 0.05]
            except Exception as e:
                raise
        # paired NREM > REM difference: cluster permutation over time
        sn, sr = D["NREM"]["subs"], D["REM"]["subs"]
        cn = {s: i for i, s in enumerate(sn)}
        cr = {s: i for i, s in enumerate(sr)}
        both = [s for s in sn if s in cr]
        dX = (cur["NREM"][[cn[s] for s in both], :] -
              cur["REM"][[cr[s] for s in both], :])
        try:
            _, dcl, dpv, _ = permutation_cluster_1samp_test(
                dX[:, post], n_permutations=5000, seed=7, tail=1,
                verbose=False)
            sig_diff = [(time[post][cl], pv) for cl, pv in zip(dcl, dpv)
                        if pv < 0.05]
        except Exception as e:
            raise
            sig_diff = []
        if sig_diff:
            print("  %s NREM>REM clusters: %s"
                  % (bname, ["%.2f..%.2f s p=%.4f"
                             % (tt[0], tt[-1], pv)
                             for tt, pv in sig_diff]))
        # NREM vs REM paired t at the response window
        wm = (time >= w0) & (time <= w1)
        a = pd.Series(cur["NREM"][:, wm].mean(axis=1), index=D["NREM"]["subs"])
        b = pd.Series(cur["REM"][:, wm].mean(axis=1), index=D["REM"]["subs"])
        common = a.index.intersection(b.index)
        t = p = np.nan
        if len(common) > 2:
            t, p = ttest_rel(a[common], b[common])
            ax.text(0.97, 0.95, "NREM vs REM: t$_{%d}$ = %.2f, %s"
                    % (len(common) - 1, abs(t), fmt_p(p)),
                    transform=ax.transAxes, ha="right", va="top",
                    fontsize=8.5)
        for cond in ("NREM", "REM"):
            v = (a if cond == "NREM" else b).dropna()
            t0, p0 = ttest_1samp(v, 0)
            stats_rows.append({
                "band": bname, "window": "%g–%g s" % (w0, w1), "cond": cond,
                "n": len(v), "mean": v.mean(),
                "ci95": 1.96 * v.std(ddof=1) / np.sqrt(len(v)),
                "t_vs0": t0, "p_vs0": p0,
                "t_NREMvsREM": t if cond == "NREM" else np.nan,
                "p_NREMvsREM": p if cond == "NREM" else np.nan,
                "n_pairs": len(common) if cond == "NREM" else np.nan})
        panels.append({"ax": ax, "sig": sig, "sig_diff": sig_diff,
                       "title": "%s band (%g–%g Hz)" % (bname, f0, f1)})
    # single ylim extension on the shared axis (sharey propagates it once)
    ymin, ymax = axes[0].get_ylim()
    axes[0].set_ylim(ymin - 0.18 * (ymax - ymin), ymax)
    ymin, ymax = axes[0].get_ylim()
    span = ymax - ymin
    for info in panels:
        ax = info["ax"]
        for (cond, col), yf in zip((("NREM", COL_NREM), ("REM", COL_REM)),
                                   (0.10, 0.045)):
            for tt, pv in info["sig"].get(cond, []):
                ax.plot([tt[0], tt[-1]], [ymin + yf * span] * 2, color=col,
                        lw=3, solid_capstyle="butt")
        for tt, pv in info["sig_diff"]:
            ax.plot([tt[0], tt[-1]], [ymin + 0.155 * span] * 2, color="k",
                    lw=3, solid_capstyle="butt")
        ax.axvline(CUE_T0, color="k", ls="--", lw=0.9)
        ax.axhline(0, color="0.6", lw=0.6)
        ax.set_title(info["title"], fontsize=10.5)
        ax.set_xlabel("Time from cue onset (s)", fontsize=10)
        ax.set_xlim(-1, 4)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(labelsize=9)
    axes[0].set_ylabel("Standardised power (z)", fontsize=10)
    from matplotlib.lines import Line2D
    handles, labels = axes[0].get_legend_handles_labels()
    handles.append(Line2D([], [], color="k", lw=3))
    labels.append("NREM > REM (cluster p < 0.05)")
    axes[0].legend(handles, labels, fontsize=8.5, frameon=False,
                   loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "Fig7e" + ".png"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, "Fig7e" + ".svg"), bbox_inches="tight")
    plt.close(fig)
    print("saved panel2_curves%s" % "")

    print(pd.DataFrame(stats_rows).round(4).to_string(index=False))

if __name__ == "__main__":
    main()
