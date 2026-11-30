#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Slow-wave cortical involvement & traveling-wave analysis.

Reproduces the analysis of Sharon et al., Nature Neuroscience (2026),
"Human tau pathology is associated with lonely, nontraveling slow waves
linked to memory impairment" (Fig. 2a-e), adapted to the 64-channel
two-night dataset (55 EEG electrodes after dropping EOG/ECG/EMG).

Per-subject pipeline
--------------------
1. Load EEGLAB .set/.fdt (NREM, preprocessed), keep EEG channels
   (drops any channel whose name contains EOG/ECG/EMG).
2. Artifact windows: 5-s windows with |x| > 400 uV are marked and any
   event inside them is discarded (paper criterion).
3. Single-channel slow-wave detection with YASA (paper implementation):
   0.3-1.5 Hz, negative peaks -40..-200 uV, positive peaks 10..150 uV,
   peak-to-peak 75-300 uV, negative phase 0.3-1.5 s, positive phase 0.1-1 s.
4. Multichannel grouping: all detections are sorted by negative-peak time
   at 10-ms resolution (ties broken by negative-peak amplitude). The first
   detection is the wave origin. A subsequent detection joins the current
   wave if its channel is new AND its negative peak precedes the
   mid-crossing (negative-to-positive zero crossing) of the previously
   joined electrode; otherwise it starts a new wave (chaining rule).
5. Metrics:
   - cortical involvement per wave = n_detecting_channels / n_EEG_channels
     (subject mean over multichannel waves [>=2 ch], and over all waves)
   - trajectory counts origin -> destination (waves with >= 2 channels)
   - distance traveled = max pairwise 3D Euclidean distance between the
     electrodes of the same wave (mm, standard 10-05 positions;
     waves with > 2 channels, paper criterion)
   - frontal-origin fraction
   - subjects with < 25 multichannel waves are flagged excluded (paper)

Usage
-----
python analyse_slow_wave_involvement_and_travel.py run  --dataset "inputs/first_night=night1" \
                                  --dataset "inputs/second_night=night2" \
                                  --out results [--max 999] [--jobs 4]
python analyse_slow_wave_involvement_and_travel.py figure --results results --out fig2_ae.png
"""

import argparse
import json
import os
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

# Paper constants
BAD_WIN_S = 5.0          # artifact window length (s)
BAD_THR_UV = 400.0       # amplitude threshold within window (uV)
AMP_PTP = (75, 300)      # yasa amp_ptp override (paper: 75-300 uV; yasa default 75-350)
MIN_MULTI_WAVES = 25     # subjects below this are flagged excluded (paper)
MIN_CH_TRAJ = 2          # waves with >= 2 channels contribute trajectories
MIN_CH_DIST = 3          # waves with > 2 channels contribute distance (paper)
TIE_MS = 10              # negative-peak sort resolution (ms)

EEG_EXCLUDE_SUBSTR = ("EOG", "ECG", "EMG")


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
def is_frontal(name):
    """Frontal electrodes: Fp*, AF*, and the F row (Fz F1..F8), excluding FC*/FT*."""
    u = name.upper()
    if u.startswith(("FP", "AF")):
        return True
    return u.startswith("F") and not u.startswith(("FC", "FT"))


def pick_eeg_names(all_names):
    keep = [c for c in all_names if not any(k in c.upper() for k in EEG_EXCLUDE_SUBSTR)]
    return keep


# ---- scalp regions (10-10 naming convention) for top-view annotation ----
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


def get_positions(ch_names):
    """Standard 10-05 3D positions (meters) for the given channels."""
    import mne
    mne.set_log_level("ERROR")
    montage = mne.channels.make_standard_montage("standard_1005")
    ch_pos = montage.get_positions()["ch_pos"]
    missing = [c for c in ch_names if c not in ch_pos]
    if missing:
        raise ValueError("channels missing from standard_1005 montage: %s" % missing)
    return {c: np.asarray(ch_pos[c], dtype=float) for c in ch_names}


def paper_order(ch_names, pos):
    """Electrode ordering for the panel-b matrix (paper layout).

    top -> bottom: left hemisphere back..front, frontal block (left..right),
    midline non-frontal (front..back), right hemisphere front..back.
    Frontal electrodes therefore sit in the center of the matrix.
    """
    x = {c: pos[c][0] for c in ch_names}
    y = {c: pos[c][1] for c in ch_names}
    left = sorted([c for c in ch_names if x[c] < -0.01 and not is_frontal(c)], key=lambda c: y[c])          # back -> front
    right = sorted([c for c in ch_names if x[c] > 0.01 and not is_frontal(c)], key=lambda c: -y[c])         # front -> back
    frontal = sorted([c for c in ch_names if is_frontal(c) and abs(x[c]) > 0.01], key=lambda c: x[c])       # left -> right
    mid_nonf = sorted([c for c in ch_names if abs(x[c]) <= 0.01 and not is_frontal(c)], key=lambda c: -y[c])  # front -> back
    order = left + frontal + mid_nonf + right
    assert sorted(order) == sorted(ch_names), "ordering must be a permutation"
    return order


# ----------------------------------------------------------------------------
# per-subject analysis
# ----------------------------------------------------------------------------
def group_waves(summary_df):
    """Chain single-channel detections into multichannel waves (paper rule).

    Returns list of dicts {origin, chans(set of int idx), t0}.
    """
    neg = summary_df["NegPeak"].to_numpy()
    mid = summary_df["MidCrossing"].to_numpy()
    val = summary_df["ValNegPeak"].to_numpy()
    ch = summary_df["IdxChannel"].to_numpy()
    order = np.lexsort((val, np.round(neg * 1000.0 / TIE_MS)))  # primary: 10-ms bins
    neg, mid, ch = neg[order], mid[order], ch[order]

    waves = []
    cur = None
    for k in range(len(neg)):
        c, t, m = int(ch[k]), float(neg[k]), float(mid[k])
        if cur is None:
            cur = {"origin": c, "chans": {c}, "t0": t, "deadline": m}
        elif t < cur["deadline"]:
            if c not in cur["chans"]:
                cur["chans"].add(c)
                cur["deadline"] = m
        else:
            waves.append(cur)
            cur = {"origin": c, "chans": {c}, "t0": t, "deadline": m}
    if cur:
        waves.append(cur)
    return waves


def process_subject(set_path, night, out_dir):
    """Full per-subject pipeline. Writes <out_dir>/<night>/<sub>_swtravel.npz + .json."""
    import mne
    import yasa

    mne.set_log_level("ERROR")
    sub = os.path.basename(set_path).replace("_NREM.set", "")
    night_dir = os.path.join(out_dir, night)
    os.makedirs(night_dir, exist_ok=True)
    npz_path = os.path.join(night_dir, sub + "_swtravel.npz")
    json_path = os.path.join(night_dir, sub + "_swtravel.json")

    raw = mne.io.read_raw_eeglab(set_path, preload=True)
    eeg_names = pick_eeg_names(raw.ch_names)
    raw.pick(eeg_names)
    sf = raw.info["sfreq"]
    data = (raw.get_data() * 1e6).astype(np.float32)  # uV
    n_ch, n_times = data.shape
    del raw

    # --- artifact windows (5 s, |x| > 400 uV) -------------------------------
    win_n = int(round(BAD_WIN_S * sf))
    n_win = int(np.ceil(n_times / win_n))
    padded = np.zeros((n_ch, n_win * win_n), dtype=np.float32)
    padded[:, :n_times] = np.abs(data)
    bad_win = padded.reshape(n_ch, n_win, win_n).max(axis=(0, 2)) > BAD_THR_UV
    del padded
    frac_bad = float(bad_win.mean())

    # --- single-channel detection (YASA, paper parameters) -----------------
    sw = yasa.sw_detect(data, sf=sf, ch_names=eeg_names, amp_ptp=AMP_PTP, verbose=False)
    del data
    if sw is None:
        result = {"sub": sub, "night": night, "error": "no slow waves detected"}
        with open(json_path, "w") as f:
            json.dump(result, f)
        return result
    s = sw.summary()
    n_events_raw = len(s)

    keep = ~bad_win[np.clip((s["NegPeak"].to_numpy() / BAD_WIN_S).astype(int), 0, n_win - 1)]
    s = s[keep].reset_index(drop=True)
    n_events = len(s)
    if n_events == 0:
        result = {"sub": sub, "night": night, "error": "no events after artifact windows"}
        with open(json_path, "w") as f:
            json.dump(result, f)
        return result

    # --- group into multichannel waves --------------------------------------
    waves = group_waves(s)
    n_waves = len(waves)
    n_multi = sum(1 for w in waves if len(w["chans"]) >= MIN_CH_TRAJ)
    n_prop = sum(1 for w in waves if len(w["chans"]) >= MIN_CH_DIST)

    # --- metrics -------------------------------------------------------------
    pos = get_positions(eeg_names)
    P = np.stack([pos[c] for c in eeg_names]) * 1000.0            # mm
    D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))   # pairwise distance, mm

    inv_all = np.array([len(w["chans"]) / n_ch for w in waves], dtype=np.float32)
    inv_multi = inv_all[[i for i, w in enumerate(waves) if len(w["chans"]) >= MIN_CH_TRAJ]]
    dists = np.array(
        [D[np.ix_(list(w["chans"]), list(w["chans"]))].max()
         for w in waves if len(w["chans"]) >= MIN_CH_DIST], dtype=np.float32)

    traj = np.zeros((n_ch, n_ch), dtype=np.int32)
    origin_counts = np.zeros(n_ch, dtype=np.int32)
    frontal_mask = np.array([is_frontal(c) for c in eeg_names])
    for w in waves:
        origin_counts[w["origin"]] += 1
        if len(w["chans"]) >= MIN_CH_TRAJ:
            for c in w["chans"]:
                if c != w["origin"]:
                    traj[w["origin"], c] += 1

    mean_inv_multi = float(inv_multi.mean()) if len(inv_multi) else np.nan
    mean_inv_all = float(inv_all.mean()) if len(inv_all) else np.nan
    mean_dist = float(dists.mean()) if len(dists) else np.nan
    frontal_origin_frac = float(origin_counts[frontal_mask].sum() / max(origin_counts.sum(), 1))
    excluded = n_multi < MIN_MULTI_WAVES

    np.savez_compressed(
        npz_path,
        traj=traj, origin_counts=origin_counts,
        inv_all=inv_all, dists=dists,
        ch_names=np.array(eeg_names), pos_mm=P,
    )
    result = {
        "sub": sub, "night": night, "set": set_path,
        "sfreq": sf, "n_eeg": n_ch,
        "frac_bad_windows": frac_bad,
        "n_events_raw": int(n_events_raw), "n_events": int(n_events),
        "n_waves": int(n_waves), "n_multi_waves": int(n_multi), "n_prop_waves": int(n_prop),
        "mean_involvement_multi_pct": mean_inv_multi * 100 if mean_inv_multi == mean_inv_multi else None,
        "mean_involvement_all_pct": mean_inv_all * 100 if mean_inv_all == mean_inv_all else None,
        "mean_distance_mm": mean_dist if mean_dist == mean_dist else None,
        "frontal_origin_frac_pct": frontal_origin_frac * 100,
        "excluded_lt25multi": bool(excluded),
    }
    with open(json_path, "w") as f:
        json.dump(result, f, indent=1)
    return result


def _worker(payload):
    set_path, night, out_dir = payload
    try:
        return process_subject(set_path, night, out_dir)
    except Exception:
        return {"sub": os.path.basename(set_path), "night": night,
                "error": traceback.format_exc(limit=3)}


# ----------------------------------------------------------------------------
# run
# ----------------------------------------------------------------------------
def cmd_run(args):
    datasets = []
    for spec in args.dataset:
        if "=" not in spec:
            sys.exit("--dataset must be DIR=NAME, got: " + spec)
        d, name = spec.rsplit("=", 1)
        sets = sorted(f for f in os.listdir(d) if f.endswith(".set"))
        if args.max and args.max > 0:
            sets = sets[: args.max]
        if not sets:
            sys.exit("no .set files in " + d)
        for f in sets:
            sub = f.replace("_NREM.set", "")
            if os.path.exists(os.path.join(args.out, name, sub + "_swtravel.json")):
                print("[skip] %s (%s): result exists" % (sub, name))
                continue
            datasets.append((os.path.join(d, f), name, args.out))
    print("subjects to process: %d" % len(datasets))

    done = 0
    if args.jobs <= 1:
        for p in datasets:
            _report(_worker(p))
            done += 1
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            futs = [ex.submit(_worker, p) for p in datasets]
            for fut in as_completed(futs):
                _report(fut.result())
                done += 1
    print("finished %d subjects" % done)


def _report(r):
    if "error" in r:
        print("[FAIL] %s (%s): %s" % (r["sub"], r["night"], str(r["error"])[:120]))
    else:
        print("[%s] %s: waves=%d multi=%d prop=%d invol=%.2f%% dist=%.1f mm%s" % (
            r["night"], r["sub"], r["n_waves"], r["n_multi_waves"], r["n_prop_waves"],
            r["mean_involvement_multi_pct"] or -1, r["mean_distance_mm"] or -1,
            "  EXCLUDED(<25 multi)" if r["excluded_lt25multi"] else ""))


# ----------------------------------------------------------------------------
# figure
# ----------------------------------------------------------------------------
def _load_results(results_dir):
    import pandas as pd
    rows = []
    for night in sorted(os.listdir(results_dir)):
        ndir = os.path.join(results_dir, night)
        if not os.path.isdir(ndir):
            continue
        for f in sorted(os.listdir(ndir)):
            if f.endswith("_swtravel.json"):
                with open(os.path.join(ndir, f)) as fh:
                    r = json.load(fh)
                r["npz"] = os.path.join(ndir, f.replace(".json", ".npz"))
                rows.append(r)
    return pd.DataFrame(rows)


def cmd_figure(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import gridspec
    from scipy.stats import wilcoxon
    import pandas as pd

    df = _load_results(args.results)
    if df.empty:
        sys.exit("no results found in " + args.results)
    if "error" in df.columns:
        df = df[df["error"].isna()]
    df = df[~df["excluded_lt25multi"]]
    if args.exclude:
        ex = [s.strip() for s in args.exclude.split(",") if s.strip()]
        df = df[~df["sub"].isin(ex)]
        print("excluding subjects: %s" % ", ".join(ex))
    nights = sorted(df["night"].unique())
    if len(nights) < 2:
        print("warning: only one night found (%s); panels will use it only" % nights)
    night_label = {"night1": "Night 1 (cued)", "night2": "Night 2 (undisturbed)"}
    colors = {"night1": "#D643A6", "night2": "#3B6FD4"}  # magenta / blue as in the paper

    inv_col = "mean_involvement_multi_pct" if args.involvement == "multi" else "mean_involvement_all_pct"

    # ---- trajectories (mean across subjects per night) ----------------------
    traj_mean, origin_mean, ch_names, order, P = {}, {}, None, None, None
    for night in nights:
        sub = df[df["night"] == night]
        acc, ori, n = None, None, 0
        for _, r in sub.iterrows():
            z = np.load(r["npz"])
            acc = z["traj"].astype(float) if acc is None else acc + z["traj"]
            ori = z["origin_counts"].astype(float) if ori is None else ori + z["origin_counts"]
            ch_names = list(z["ch_names"]); P = z["pos_mm"]
            n += 1
        traj_mean[night] = acc / n
        origin_mean[night] = ori / n
    pos = {c: P[i] for i, c in enumerate(ch_names)}
    order = paper_order(ch_names, pos)
    oi = [ch_names.index(c) for c in order]

    # ---- stats ----------------------------------------------------------------
    stat_txt = ""
    if len(nights) == 2:
        a = df[df["night"] == nights[0]].set_index("sub")[inv_col]
        b = df[df["night"] == nights[1]].set_index("sub")[inv_col]
        common = a.index.intersection(b.index)
        if len(common) >= 5:
            t, p_inv = wilcoxon(a[common], b[common])
        else:
            p_inv = np.nan
        a = df[df["night"] == nights[0]].set_index("sub")["mean_distance_mm"]
        b = df[df["night"] == nights[1]].set_index("sub")["mean_distance_mm"]
        common = a.index.intersection(b.index)
        if len(common) >= 5:
            t, p_dist = wilcoxon(a[common], b[common])
        else:
            p_dist = np.nan
        stat_txt = "Wilcoxon paired: involvement p=%.3g, distance p=%.3g" % (p_inv, p_dist)
        print(stat_txt)

    # ---- layout -----------------------------------------------------------------
    fig = plt.figure(figsize=(15, 10))
    gs = gridspec.GridSpec(2, 4, figure=fig, height_ratios=[1, 1.15],
                           hspace=0.35, wspace=0.35)

    def boxpanel(ax, col, ylabel, title):
        data = [df[df["night"] == nt][col].dropna().to_numpy() for nt in nights]
        bp = ax.boxplot(data, patch_artist=True, widths=0.55, showfliers=False,
                        whis=(0, 100), medianprops=dict(color="k", lw=1.6))
        for patch, nt in zip(bp["boxes"], nights):
            patch.set_facecolor(colors[nt]); patch.set_alpha(0.55); patch.set_edgecolor("k")
        rng = np.random.RandomState(0)
        for i, (d, nt) in enumerate(zip(data, nights), start=1):
            x = rng.uniform(i - 0.13, i + 0.13, size=len(d))
            ax.scatter(x, d, s=14, color=colors[nt], alpha=0.75, edgecolor="k", lw=0.3, zorder=3)
        ax.set_xticks(range(1, len(nights) + 1))
        ax.set_xticklabels([night_label.get(nt, nt) for nt in nights], fontsize=9)
        ax.set_ylabel(ylabel, fontsize=10)
        ax.set_title(title, fontsize=11)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)

    ax_a = fig.add_subplot(gs[0, 0])
    boxpanel(ax_a, inv_col, "Mean cortical involvement (%)", "a  Cortical involvement")
    ax_c = fig.add_subplot(gs[0, 3])
    boxpanel(ax_c, "mean_distance_mm", "Mean distance traveled (mm)", "c  Distance traveled")

    # panel b: trajectory matrices
    for k, night in enumerate(nights[:2]):
        ax = fig.add_subplot(gs[0, 1 + k])
        M = traj_mean[night][np.ix_(oi, oi)]
        im = ax.imshow(M, cmap="viridis", interpolation="nearest")
        ax.set_title("b  Trajectories - %s" % night_label.get(night, night), fontsize=10)
        ax.set_xticks([]); ax.set_yticks([])
        ax.text(-0.02, 0.5, "origin", rotation=90, va="center", ha="right",
                transform=ax.transAxes, fontsize=8, color="gray")
        ax.text(0.5, -0.04, "destination", ha="center", va="top",
                transform=ax.transAxes, fontsize=8, color="gray")
        ax.text(0.5, 1.16 if k else 1.30, "", transform=ax.transAxes)
        cb = fig.colorbar(im, ax=ax, fraction=0.045)
        cb.set_label("waves / pair", fontsize=8)
        if k == 0:
            ax.annotate("L back", xy=(0.02, 0.04), xycoords="axes fraction",
                        fontsize=7, color="w", weight="bold")
            ax.annotate("R back", xy=(0.80, 0.96), xycoords="axes fraction",
                        fontsize=7, color="w", weight="bold")

    # panels d/e: top-view scalp plots of origins & outgoing trajectories
    def panel2d(ax, night):
        from matplotlib.lines import Line2D
        from matplotlib.patches import Circle, Arc
        import matplotlib.cm as cm
        x, y = P[:, 0], P[:, 1]
        cnt = origin_mean[night]
        cmax = cnt.max()
        cmap = plt.get_cmap("viridis")
        norm = plt.Normalize(0, cmax)
        ecol = [cmap(norm(v)) for v in cnt]

        # head outline (top view), nose and ears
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

        # brain-region shading + labels, then trajectories (below electrodes)
        draw_regions(ax, ch_names, pos)
        M = traj_mean[night]
        pairs = [(i, j, M[i, j]) for i in range(len(ch_names)) for j in range(len(ch_names)) if i != j]
        pairs.sort(key=lambda t: -t[2])
        cmax_l = pairs[0][2]
        for i, j, v in pairs[: args.top_lines]:
            ax.plot([x[i], x[j]], [y[i], y[j]], color=ecol[i],
                    lw=0.25 + 1.4 * (v / cmax_l) ** 0.8,
                    alpha=0.25 + 0.6 * (v / cmax_l) ** 0.8,
                    zorder=2, solid_capstyle="round")

        # electrodes: size and colour = waves originating (small, topomap-like)
        ax.scatter(x, y, s=5 + 55 * (cnt / cmax) ** 1.2, c=ecol,
                   edgecolor="k", lw=0.4, zorder=5)

        # orientation labels and scale bar
        ax.text(0, r_head * 1.26, "front", ha="center", fontsize=7.5, color="0.3")
        ax.text(-r_head * 1.16, 0, "L", ha="center", va="center", fontsize=8, color="0.3")
        ax.text(r_head * 1.16, 0, "R", ha="center", va="center", fontsize=8, color="0.3")
        ax.plot([r_head * 0.45, r_head * 0.45 + 50], [-r_head * 1.06, -r_head * 1.06],
                color="k", lw=1.5, zorder=5)
        ax.text(r_head * 0.45 + 25, -r_head * 0.99, "50 mm", ha="center", va="bottom", fontsize=7)

        handles = [
            Line2D([], [], marker="o", ls="", markerfacecolor="0.6", markeredgecolor="k",
                   markersize=5, label="dot: size & colour = wave origins"),
            Line2D([], [], color="0.5", lw=1.8,
                   label="line: width = wave count per path"),
        ]
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.02),
                  fontsize=6, frameon=False)

        sm = cm.ScalarMappable(norm=norm, cmap=cmap)
        cb = fig.colorbar(sm, ax=ax, shrink=0.6, pad=0.04)
        cb.set_label("waves originating", fontsize=7.5)
        cb.ax.tick_params(labelsize=7)

        ax.set_aspect("equal")
        ax.set_xlim(-r_head * 1.28, r_head * 1.28)
        ax.set_ylim(-r_head * 1.28, r_head * 1.34)
        ax.axis("off")
        ax.set_title("%s  Origins & trajectories (top view) - %s" % (
            "d" if night == nights[0] else "e", night_label.get(night, night)), fontsize=10)

    if len(nights) >= 1:
        ax_d = fig.add_subplot(gs[1, 0:2])
        panel2d(ax_d, nights[0])
    if len(nights) >= 2:
        ax_e = fig.add_subplot(gs[1, 2:4])
        panel2d(ax_e, nights[1])

    fig.suptitle("Slow-wave cortical involvement and traveling propagation (64-channel EEG)"
                 + ("\n" + stat_txt if stat_txt else ""), fontsize=12, y=0.98)
    fig.savefig(args.out, dpi=300, bbox_inches="tight")
    print("figure saved:", args.out)

    # group-level CSV
    out_csv = args.out.rsplit(".", 1)[0] + "_metrics.csv"
    df.to_csv(out_csv, index=False)
    print("per-subject metrics:", out_csv)

    for nt in nights:
        sub = df[df["night"] == nt]
        print("[%s] n=%d  involvement=%.2f±%.2f%%  distance=%.1f±%.1f mm  frontal-origin=%.1f%%" % (
            nt, len(sub), sub[inv_col].mean(), sub[inv_col].std(),
            sub["mean_distance_mm"].mean(), sub["mean_distance_mm"].std(),
            sub["frontal_origin_frac_pct"].mean()))
    print("(reference, Sharon et al. young 19-ch cohort: involvement 24.98±4.56%, "
          "distance 144.88±6.29 mm - not directly comparable, different montage density)")


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("run")
    r.add_argument("--dataset", action="append", required=True,
                   help="DIR=NAME, e.g. inputs/first_night=night1 (repeatable)")
    r.add_argument("--out", required=True)
    r.add_argument("--max", type=int, default=0, help="max subjects per dataset (0=all)")
    r.add_argument("--jobs", type=int, default=2)

    f = sub.add_parser("figure")
    f.add_argument("--results", required=True)
    f.add_argument("--out", required=True)
    f.add_argument("--involvement", choices=["multi", "all"], default="multi")
    f.add_argument("--top-lines", type=int, default=150)
    f.add_argument("--exclude", default="",
                   help="comma-separated subject IDs to exclude, e.g. sub-009,sub-014")

    args = ap.parse_args()
    if args.cmd == "run":
        cmd_run(args)
    else:
        cmd_figure(args)


if __name__ == "__main__":
    main()
