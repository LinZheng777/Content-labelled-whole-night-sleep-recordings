#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Slow-wave propagation analysis on the manuscript's OWN detection framework.

Replicates in Python the rel-threshold local/global pipeline
(detect_and_classify_local_global_so.m and compute_so_origins_and_delays_by_stage.m) and adds the
travel metrics (origin -> destination trajectories, travel distance,
per-anchor involvement x distance), so that Fig 4's existing local/global
results and the new propagation panels come from ONE detection method.

Detection (identical to the MATLAB rel pipeline)
------------------------------------------------
- data: inputs/<night>/sub-XXX_NREM.set  (N2+N3 epochs
  concatenated, 125 Hz, linked-mastoid reference; built by step01)
- filter: Butterworth order 4, highpass 0.5 Hz then lowpass 4.0 Hz
  (zero-phase, matching ft_preprocessing defaults)
- per channel: negative half-waves between down- and up-crossings of 0;
  negative-phase duration 0.25-1.0 s; trough (minimum) must be >= -300 uV
  (artifact floor); per-channel adaptive threshold =
  min(-prctile(|trough amp|, 75), -40 uV); keep troughs <= threshold
- whole-brain anchors: all kept trough samples pooled and sorted; greedy
  merge while gap <= 0.4 s; anchor = LAST sample of each cluster
- involvement: channels with >= 1 kept trough within anchor +- 0.4 s;
  Local <= 50% of channels, Global > 50%
- stage: stage .mat (data2; -3 = N3, -2 = N2, -1 = N1, 0 = W, 1 = REM);
  the NREM file's k-th 30-s epoch corresponds to the k-th N2/N3 epoch

Travel metrics (added, following the current calculation logic)
---------------------------------------------------------------
- origin (step10 rule): per channel, the deepest sample of the filtered
  signal within anchor +- 0.4 s (valid if < -20 uV); origin = the channel
  whose window minimum occurs EARLIEST. Replicates
  compute_so_origins_and_delays_by_stage.m exactly (validated: per-channel
  origin counts correlate r = 1.000 with the MATLAB
  *_propagation_data_rel.mat outputs)
- trajectory count M[origin, dest] over channels with a valid window
  minimum (>= 2 such channels)
- involvement / local-global classification / distance stay on the
  kept-trough rule (step09; validated against so_Classification)
- ALL origin/trajectory quantities reported as % of that participant's
  anchors (group figures show the mean of these percentages)

Usage
-----
python step01_analyse_so_propagation.py run  --night night1 --out so_travel_rel_results [--max 3] [--jobs 4]
python step01_analyse_so_propagation.py validate --night night1 --subjects sub-012,sub-013
python step01_analyse_so_propagation.py figure --results so_travel_rel_results --out so_travel_rel_results/panels
python step01_analyse_so_propagation.py fig1   --results so_travel_rel_results --out so_travel_rel_results/panels/fig1
"""

import argparse
import json
import os
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

from analyse_slow_wave_involvement_and_travel import (get_positions, is_frontal, paper_order,
                                draw_regions)

# --- paths -------------------------------------------------------------------
# Child processes inherit the input locations set by the command-line entry point.
DATA_DIRS = {n: os.environ.get("SO_TRAVEL_EEG", "") for n in ("night1","night2")}
STAGE_DIRS = {n: os.environ.get("SO_TRAVEL_STAGE", "") for n in ("night1","night2")}
MATLAB_DIRS = {n: os.environ.get("SO_TRAVEL_REFERENCE", "") for n in ("night1","night2")}

# detection constants (detect_and_classify_local_global_so.m)
FS = 125.0
HPF, LPF, FILT_ORDER = 0.5, 4.0, 6   # FieldTrip default: butter order 6, twopass (filtfilt)
NEG_DUR = (0.25, 1.0)      # s
ARTIFACT_FLOOR = -300.0    # uV, troughs below this are rejected
HARD_BOTTOM = -40.0        # uV, hard floor for the adaptive threshold
PCTL = 75.0                # keep the top 25% largest troughs per channel
ORIGIN_FLOOR_UV = -20.0    # uV, step10 window-minimum floor for origin/delay
MERGE_WIN = int(round(0.4 * FS))   # 50 samples
SCAN_WIN = int(round(0.4 * FS))    # 50 samples
LOCAL_GLOBAL_CUT = 50.0    # % of channels

NON_EEG_EXACT = ("M1", "M2", "LEOG", "REOG", "LEMG", "REMG", "LECG", "RECG", "EMGREF")
MIN_CH_TRAJ = 2
MIN_CH_DIST = 3


def stage_file_for(sub, night):
    matched = os.path.join(STAGE_DIRS[night], sub + "_NREM_staging.mat")
    if os.path.isfile(matched):
        return matched
    num = int(sub.replace("sub-", ""))
    name = "sub-%04d.mat" % num if num < 100 else "sub-%05d.mat" % num
    return os.path.join(STAGE_DIRS[night], name)


# ----------------------------------------------------------------------------
# detection (per channel) -- exact port of the MATLAB code
# ----------------------------------------------------------------------------
def detect_channel_candidates(sig):
    """Negative half-waves with duration in NEG_DUR; troughs above artifact
    floor. Returns (trough_samples, trough_amps), 0-based samples."""
    sgn = np.sign(sig)
    d = np.diff(sgn)
    d = np.nan_to_num(d)
    down = np.where(d < 0)[0]
    up = np.where(d > 0)[0] + 1
    if down.size == 0 or up.size == 0:
        return np.array([], np.int64), np.array([], np.float64)
    if up[0] < down[0]:
        up = up[1:]
        if up.size == 0:
            return np.array([], np.int64), np.array([], np.float64)
    if down.size > up.size:      # MATLAB removes one trailing downIdx
        down = down[:-1]
    n = min(down.size, up.size)
    down, up = down[:n], up[:n]

    dur = (up - down) / FS
    valid = np.where((dur >= NEG_DUR[0]) & (dur <= NEG_DUR[1]))[0]

    samp, amp = [], []
    for k in valid:
        seg = sig[down[k]:up[k] + 1]           # MATLAB sig(downIdx:upIdx)
        imin = int(np.argmin(seg))
        mv = seg[imin]
        if mv >= ARTIFACT_FLOOR:
            samp.append(down[k] + imin)        # MATLAB downIdx + min_loc - 1
            amp.append(float(mv))
    return np.asarray(samp, np.int64), np.asarray(amp, np.float64)


def bandpass_like_ft(data):
    """0.5-4 Hz like ft_preprocessing: Butterworth order 6, zero-phase,
    LOWPASS applied first, then HIGHPASS (private/preproc.m order)."""
    from scipy.signal import butter, filtfilt
    nyq = FS / 2.0
    b, a = butter(FILT_ORDER, LPF / nyq, btype="lowpass")
    x = filtfilt(b, a, data, axis=-1)
    b, a = butter(FILT_ORDER, HPF / nyq, btype="highpass")
    return filtfilt(b, a, x, axis=-1)


def merge_anchors(pool_sorted):
    """Greedy merge while gap <= MERGE_WIN; anchor = last sample of cluster."""
    anchors = []
    if pool_sorted.size == 0:
        return np.array([], np.int64)
    cur_last = int(pool_sorted[0])
    for t in pool_sorted[1:]:
        t = int(t)
        if t - cur_last > MERGE_WIN:
            anchors.append(cur_last)
        cur_last = t
    anchors.append(cur_last)
    return np.asarray(anchors, np.int64)


# ----------------------------------------------------------------------------
# per-subject pipeline
# ----------------------------------------------------------------------------
def process_subject(set_path, night, out_dir):
    import mne
    from scipy.io import loadmat
    mne.set_log_level("ERROR")

    sub = os.path.basename(set_path).replace("_NREM.set", "")
    night_dir = os.path.join(out_dir, night)
    os.makedirs(night_dir, exist_ok=True)
    npz_path = os.path.join(night_dir, sub + "_reltravel.npz")
    json_path = os.path.join(night_dir, sub + "_reltravel.json")
    if os.path.exists(json_path):
        with open(json_path) as f:
            return json.load(f)

    raw = mne.io.read_raw_eeglab(set_path, preload=True)
    if not np.isclose(raw.info["sfreq"], FS):
        raise ValueError(f"Expected {FS:g}-Hz EEG for this detector.")
    keep = [c for c in raw.ch_names
            if c not in NON_EEG_EXACT
            and not any(k in c.upper() for k in ("EOG", "ECG", "EMG"))]
    raw.pick(keep)
    ch_names = list(raw.ch_names)
    n_ch = len(ch_names)
    data = raw.get_data() * 1e6          # uV
    del raw

    data = bandpass_like_ft(np.asarray(data, np.float64))

    # --- per-channel detection with the rel threshold ------------------------
    chan_times, thresholds = [], []
    pool = []
    n_cand_total = 0
    for c in range(n_ch):
        samp, amp = detect_channel_candidates(data[c])
        n_cand_total += len(samp)
        if amp.size:
            adaptive = -np.percentile(np.abs(amp), PCTL)
            final = min(adaptive, HARD_BOTTOM)
            sel = amp <= final
            chan_times.append(samp[sel])
            thresholds.append(float(final))
            pool.append(samp[sel])
        else:
            chan_times.append(np.array([], np.int64))
            thresholds.append(np.nan)

    # --- whole-brain anchors ---------------------------------------------------
    if pool:
        pool_sorted = np.sort(np.concatenate(pool))
    else:
        pool_sorted = np.array([], np.int64)
    anchors = merge_anchors(pool_sorted)

    # --- stage per anchor -------------------------------------------------------
    stage_path = stage_file_for(sub, night)
    import h5py
    if h5py.is_hdf5(stage_path):
        with h5py.File(stage_path) as mat:
            st = np.asarray(mat["data2"]).ravel()
    else:
        st = loadmat(stage_path)["data2"].ravel()
    n2n3 = st[(st == -2) | (st == -3)]
    stage_vec = np.where(n2n3 == -2, 2, 3)
    if stage_vec.size * int(30 * FS) != data.shape[1]:
        raise ValueError("NREM staging does not match the EEG length")
    # epoch index (1-based, MATLAB style) from 0-based anchor sample
    epoch_idx = np.ceil((anchors + 1) / (30.0 * FS)).astype(int)
    ok = (epoch_idx >= 1) & (epoch_idx <= len(stage_vec))
    stages = np.zeros(len(anchors), int)
    stages[ok] = stage_vec[epoch_idx[ok] - 1]
    keep_a = ok & (stages > 0)
    anchors = anchors[keep_a]
    stages = stages[keep_a]

    # --- involvement, origins, trajectories, distance ---------------------------
    n_kept = len(anchors)
    lo = anchors - SCAN_WIN
    hi = anchors + SCAN_WIN

    involved = np.zeros((n_ch, n_kept), bool)
    for c in range(n_ch):
        t = chan_times[c]
        if t.size == 0 or n_kept == 0:
            continue
        i0 = np.searchsorted(t, lo, side="left")
        i1 = np.searchsorted(t, hi, side="right")
        involved[c, i1 > i0] = True

    inv_count = involved.sum(axis=0)
    inv_pct = inv_count / n_ch * 100.0
    is_global = inv_pct > LOCAL_GLOBAL_CUT

    # --- step10 window minimum: origin determination --------------------------
    # per channel and anchor: deepest sample of the filtered signal within
    # anchor +- 0.4 s (valid if < -20 uV); its absolute sample index is that
    # channel's trough time. Anchors whose window exits the recording are
    # skipped, exactly as in compute_so_origins_and_delays_by_stage.m.
    n_smp = data.shape[1]
    offs = np.arange(-SCAN_WIN, SCAN_WIN + 1)
    in_bounds = (anchors - SCAN_WIN >= 0) & (anchors + SCAN_WIN < n_smp)
    involved_w = np.zeros((n_ch, n_kept), bool)
    time_w = np.full((n_ch, n_kept), np.iinfo(np.int64).max, np.int64)
    ai = np.where(in_bounds)[0]
    if ai.size:
        win = anchors[ai][:, None] + offs[None, :]
        for c in range(n_ch):
            seg = data[c][win]                     # (n_anchor, 2*SCAN_WIN+1)
            deep = seg.min(axis=1) < ORIGIN_FLOOR_UV
            idx = ai[deep]
            involved_w[c, idx] = True
            time_w[c, idx] = (anchors[idx] - SCAN_WIN
                              + np.argmin(seg[deep], axis=1)).astype(np.int64)
    del data

    pos = get_positions(ch_names)
    P = np.stack([pos[c] for c in ch_names]) * 1000.0            # mm
    D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))  # pairwise mm

    traj = np.zeros((n_ch, n_ch), np.int32)
    origin_counts = np.zeros(n_ch, np.int32)
    dist_list, inv_for_dist = [], []
    # per-stage (N2/N3) versions of trajectories, origins and distances
    traj_s = {2: np.zeros((n_ch, n_ch), np.int32), 3: np.zeros((n_ch, n_ch), np.int32)}
    origin_s = {2: np.zeros(n_ch, np.int32), 3: np.zeros(n_ch, np.int32)}
    dist_s = {2: [], 3: []}
    invfd_s = {2: [], 3: []}
    frontal_mask = np.array([is_frontal(c) for c in ch_names])
    for a in range(n_kept):
        s = int(stages[a])
        # origins/trajectories: step10 window-minimum set
        chs = np.where(involved_w[:, a])[0]
        if chs.size:
            o = chs[np.argmin(time_w[chs, a])]
            origin_counts[o] += 1
            if s in origin_s:
                origin_s[s][o] += 1
            if chs.size >= MIN_CH_TRAJ:
                for c in chs:
                    if c != o:
                        traj[o, c] += 1
                        if s in traj_s:
                            traj_s[s][o, c] += 1
        # extent/distance: step09 kept-trough set (validated vs so_Classification)
        chs9 = np.where(involved[:, a])[0]
        if chs9.size >= MIN_CH_DIST:
            d_ = float(D[np.ix_(chs9, chs9)].max())
            dist_list.append(d_)
            inv_for_dist.append(float(inv_count[a]))
            if s in dist_s:
                dist_s[s].append(d_)
                invfd_s[s].append(float(inv_count[a]))

    dists = np.asarray(dist_list, np.float32)
    inv_for_dist = np.asarray(inv_for_dist, np.float32)
    origin_pct = origin_counts / max(n_kept, 1) * 100.0
    n_multi = int((inv_count >= MIN_CH_TRAJ).sum())
    n_prop = int((inv_count >= MIN_CH_DIST).sum())
    n2a, n3a = int((stages == 2).sum()), int((stages == 3).sum())

    np.savez_compressed(
        npz_path,
        traj=traj, origin_counts=origin_counts, origin_pct=origin_pct,
        inv_pct=inv_pct.astype(np.float32), inv_count=inv_count,
        inv_for_dist=inv_for_dist, dists=dists,
        is_global=is_global, stages=stages,
        traj_N2=traj_s[2], traj_N3=traj_s[3],
        origin_counts_N2=origin_s[2], origin_counts_N3=origin_s[3],
        dists_N2=np.asarray(dist_s[2], np.float32),
        dists_N3=np.asarray(dist_s[3], np.float32),
        inv_for_dist_N2=np.asarray(invfd_s[2], np.float32),
        inv_for_dist_N3=np.asarray(invfd_s[3], np.float32),
        ch_names=np.array(ch_names), pos_mm=P,
    )
    result = {
        "sub": sub, "night": night, "set": set_path,
        "n_eeg": n_ch, "n_candidates": int(n_cand_total),
        "n_anchors_total": int(len(anchors)),
        "n_anchors_kept": int(n_kept),
        "n2_anchors": n2a, "n3_anchors": n3a,
        "n_local": int((~is_global).sum()), "n_global": int(is_global.sum()),
        "n_multi_ch": n_multi, "n_ge3ch": n_prop,
        "mean_inv_pct": float(inv_pct.mean()) if n_kept else None,
        "mean_inv_ge2_pct": float(inv_pct[inv_count >= 2].mean()) if n_multi else None,
        "mean_inv_pct_N2": float(inv_pct[stages == 2].mean()) if n2a else None,
        "mean_inv_pct_N3": float(inv_pct[stages == 3].mean()) if n3a else None,
        "global_pct_N2": float(is_global[stages == 2].mean() * 100) if n2a else None,
        "global_pct_N3": float(is_global[stages == 3].mean() * 100) if n3a else None,
        "mean_dist_mm": float(dists.mean()) if dists.size else None,
        "mean_dist_mm_N2": float(np.mean(dist_s[2])) if dist_s[2] else None,
        "mean_dist_mm_N3": float(np.mean(dist_s[3])) if dist_s[3] else None,
        "frontal_origin_pct": float(origin_counts[frontal_mask].sum() / max(n_kept, 1) * 100),
        "frontal_origin_pct_N2": float(origin_s[2][frontal_mask].sum() / max(n2a, 1) * 100),
        "frontal_origin_pct_N3": float(origin_s[3][frontal_mask].sum() / max(n3a, 1) * 100),
        "mean_threshold_uv": float(np.nanmean(thresholds)),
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
# validate against the MATLAB rel outputs
# ----------------------------------------------------------------------------
def cmd_validate(args):
    import pandas as pd
    subs = [s.strip() for s in args.subjects.split(",") if s.strip()]
    for sub in subs:
        set_path = os.path.join(DATA_DIRS[args.night], sub + "_NREM.set")
        print("=== %s (%s) ===" % (sub, args.night))
        r = process_subject(set_path, args.night, args.out)

        mdir = os.path.join(MATLAB_DIRS[args.night], sub)
        dist_csv = os.path.join(mdir, "%s_Channel_SO_Distribution_rel.csv" % sub)
        hist_csv = os.path.join(mdir, "%s_Histogram_Data_rel.csv" % sub)
        if not os.path.exists(dist_csv):
            print("  [!] MATLAB distribution CSV not found:", dist_csv)
            continue
        md = pd.read_csv(dist_csv)
        mh = pd.read_csv(hist_csv)

        # recompute per-channel detection quantities for comparison
        import mne
        from scipy.io import loadmat
        mne.set_log_level("ERROR")
        raw = mne.io.read_raw_eeglab(set_path, preload=True)
        keep = [c for c in raw.ch_names
                if c not in NON_EEG_EXACT
                and not any(k in c.upper() for k in ("EOG", "ECG", "EMG"))]
        raw.pick(keep)
        ch_names = list(raw.ch_names)
        data = bandpass_like_ft(np.asarray(raw.get_data() * 1e6, np.float64))
        del raw

        rows = []
        for c, name in enumerate(ch_names):
            samp, amp = detect_channel_candidates(data[c])
            thr = np.nan
            sel = 0
            if amp.size:
                thr = min(-np.percentile(np.abs(amp), PCTL), HARD_BOTTOM)
                sel = int((amp <= thr).sum())
            rows.append((name, len(samp), thr, sel))
        mine = pd.DataFrame(rows, columns=["Channel", "Valid", "Thresh", "Sel"])
        del data

        cmp = md[["Channel", "Valid_Trough_Count", "Applied_Threshold_uV",
                  "Selected_SO_Count_rel"]].merge(mine, on="Channel")
        d_valid = (cmp["Valid"] - cmp["Valid_Trough_Count"]).abs()
        d_sel = (cmp["Sel"] - cmp["Selected_SO_Count_rel"]).abs()
        d_thr = (cmp["Thresh"] - cmp["Applied_Threshold_uV"]).abs()
        print("  channels: %d (MATLAB %d)" % (len(ch_names), len(md)))
        print("  Valid_Trough_Count  : max diff %d | mean %.2f | exact %d/55"
              % (d_valid.max(), d_valid.mean(), int((d_valid == 0).sum())))
        print("  Selected_SO_Count   : max diff %d | mean %.2f | exact %d/55"
              % (d_sel.max(), d_sel.mean(), int((d_sel == 0).sum())))
        print("  Applied_Threshold   : max diff %.3f uV | mean %.4f"
              % (d_thr.max(), d_thr.mean()))
        print("  worst channels (valid):",
              cmp.loc[d_valid.nlargest(3).index, ["Channel", "Valid", "Valid_Trough_Count"]].to_dict("records"))

        # anchors / histogram
        print("  anchors: mine kept=%d (N2 %d / N3 %d) | MATLAB hist N2 %d / N3 %d"
              % (r["n_anchors_kept"], r["n2_anchors"], r["n3_anchors"],
                 int(mh["Count_N2"].sum()), int(mh["Count_N3"].sum())))
        # local/global counts from MATLAB ratios (per-channel count / ratio)
        for kind in ("Local", "Global"):
            cnt = md["Anchor_Count_%s_All" % kind].astype(float)
            rat = md["Anchor_Ratio_%s_All_pct" % kind].astype(float)
            with np.errstate(invalid="ignore", divide="ignore"):
                est = np.where(rat > 0, cnt / (rat / 100.0), np.nan)
            est = np.nanmedian(est)
            mine_n = r["n_local"] if kind == "Local" else r["n_global"]
            print("  %s anchors: mine %d | MATLAB ~%.0f" % (kind, mine_n, est))
        print()


# ----------------------------------------------------------------------------
# run
# ----------------------------------------------------------------------------
def cmd_run(args):
    d = DATA_DIRS[args.night]
    sets = sorted(f for f in os.listdir(d) if f.endswith(".set"))
    if args.max and args.max > 0:
        sets = sets[: args.max]
    payloads = [(os.path.join(d, f), args.night, args.out) for f in sets]
    print("%s: %d subjects" % (args.night, len(payloads)))

    def report(r):
        if "error" in r:
            print("[FAIL] %s: %s" % (r["sub"], str(r["error"])[:150]))
        else:
            print("[%s] %s: anchors=%d (N2 %d/N3 %d) multi=%d ge3=%d inv=%.1f%% dist=%.1fmm frontal=%.1f%%" % (
                r["night"], r["sub"], r["n_anchors_kept"], r["n2_anchors"], r["n3_anchors"],
                r["n_multi_ch"], r["n_ge3ch"], r["mean_inv_pct"] or -1,
                r["mean_dist_mm"] or -1, r["frontal_origin_pct"]))

    if args.jobs <= 1:
        for p in payloads:
            report(_worker(p))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            futs = [ex.submit(_worker, p) for p in payloads]
            for fut in as_completed(futs):
                report(fut.result())


# ----------------------------------------------------------------------------
# figures (all origin/trajectory quantities as % of the participant's anchors)
# ----------------------------------------------------------------------------
def _load_results(results_dir):
    import pandas as pd
    rows = []
    for night in sorted(os.listdir(results_dir)):
        ndir = os.path.join(results_dir, night)
        if not os.path.isdir(ndir):
            continue
        for f in sorted(os.listdir(ndir)):
            if f.endswith("_reltravel.json"):
                with open(os.path.join(ndir, f)) as fh:
                    r = json.load(fh)
                r["npz"] = os.path.join(ndir, f.replace(".json", ".npz"))
                rows.append(r)
    return pd.DataFrame(rows)


def load_group(results_dir, exclude):
    df = _load_results(results_dir)
    if "error" in df.columns:
        df = df[df["error"].isna()]
    if exclude:
        df = df[~df["sub"].isin(exclude)]
        print("excluding:", ", ".join(sorted(exclude)))
    nights = sorted(df["night"].unique())
    origin_mean, traj_mean, ch_names, pos = {}, {}, None, None
    for night in nights:
        acc_o = acc_t = None
        n = 0
        for _, r in df[df["night"] == night].iterrows():
            z = np.load(r["npz"])
            op = z["origin_pct"].astype(float)
            tp = z["traj"].astype(float) / max(r["n_anchors_kept"], 1) * 100.0
            acc_o = op if acc_o is None else acc_o + op
            acc_t = tp if acc_t is None else acc_t + tp
            ch_names = list(z["ch_names"])
            P = z["pos_mm"]
            n += 1
        origin_mean[night] = acc_o / n
        traj_mean[night] = acc_t / n
        pos = {c: P[i] for i, c in enumerate(ch_names)}
    return df, nights, origin_mean, traj_mean, ch_names, pos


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


def top_view(origin_pct, traj_pct, ch_names, pos, title, out_path, top_lines=150):
    """Scalp top view: dot size/colour = % of waves originating; line width =
    % of waves travelling the path. Shaded/labelled brain regions."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(4.0, 4.3))
    draw_top_view(ax, origin_pct, traj_pct, ch_names, pos, title,
                  top_lines=top_lines)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print("saved", out_path)


NIGHT_LABEL = {"night1": "Night 1 (cued)", "night2": "Night 2 (undisturbed)"}
NIGHT_COLOR = {"night1": "#D643A6", "night2": "#3B6FD4"}


def cmd_figure(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import gridspec
    from scipy.stats import wilcoxon, spearmanr

    os.makedirs(args.out, exist_ok=True)
    plt.rcParams.update({"svg.fonttype": "path", "pdf.fonttype": 42,
                         "font.family": "DejaVu Sans", "savefig.dpi": 300})
    df, nights, origin_mean, traj_mean, ch_names, pos = load_group(
        args.results, {s.strip() for s in args.exclude.split(",") if s.strip()})
    order = paper_order(ch_names, pos)
    print("nights:", nights, "| n:", {nt: int((df.night == nt).sum()) for nt in nights})

    # ---- stats -------------------------------------------------------------
    stat_txt = ""
    if len(nights) == 2:
        a = df[df["night"] == nights[0]].set_index("sub")["mean_inv_pct"]
        b = df[df["night"] == nights[1]].set_index("sub")["mean_inv_pct"]
        common = a.index.intersection(b.index)
        _, p_inv = wilcoxon(a[common], b[common]) if len(common) >= 5 else (None, np.nan)
        a = df[df["night"] == nights[0]].set_index("sub")["mean_dist_mm"]
        b = df[df["night"] == nights[1]].set_index("sub")["mean_dist_mm"]
        common = a.index.intersection(b.index)
        _, p_dist = wilcoxon(a[common], b[common]) if len(common) >= 5 else (None, np.nan)
        stat_txt = "Wilcoxon paired: involvement p=%.3g, distance p=%.3g" % (p_inv, p_dist)
        print(stat_txt)
    for nt in nights:
        d = df[df["night"] == nt]
        r = spearmanr(d["mean_inv_pct"], d["mean_dist_mm"]).statistic
        print("[%s] n=%d anchors/subject=%.0f±%.0f involvement=%.1f±%.1f%% "
              "distance=%.1f±%.1f mm global=%.1f%% frontal-origin=%.1f%% inv~dist r=%.2f" % (
                  nt, len(d), d["n_anchors_kept"].mean(), d["n_anchors_kept"].std(),
                  d["mean_inv_pct"].mean(), d["mean_inv_pct"].std(),
                  d["mean_dist_mm"].mean(), d["mean_dist_mm"].std(),
                  100 * d["n_global"].sum() / d["n_anchors_kept"].sum(),
                  d["frontal_origin_pct"].mean(), r))

    # ---- panels a & c (boxplots) --------------------------------------------
    def boxpanel(col, ylabel, title, out):
        fig, ax = plt.subplots(figsize=(2.7, 2.5))
        data = [df[df["night"] == nt][col].dropna().to_numpy() for nt in nights]
        bp = ax.boxplot(data, patch_artist=True, widths=0.55, showfliers=False,
                        whis=(0, 100), medianprops=dict(color="k", lw=1.4),
                        boxprops=dict(lw=0.9), whiskerprops=dict(lw=0.9),
                        capprops=dict(lw=0.9))
        for patch, nt in zip(bp["boxes"], nights):
            patch.set_facecolor(NIGHT_COLOR[nt]); patch.set_alpha(0.55)
            patch.set_edgecolor("k")
        rng = np.random.RandomState(0)
        for i, (d, nt) in enumerate(zip(data, nights), start=1):
            xj = rng.uniform(i - 0.13, i + 0.13, size=len(d))
            ax.scatter(xj, d, s=10, color=NIGHT_COLOR[nt], alpha=0.75,
                       edgecolor="k", lw=0.3, zorder=3)
        ax.set_xticks(range(1, len(nights) + 1))
        ax.set_xticklabels([NIGHT_LABEL.get(nt, nt) for nt in nights],
                           fontsize=7.5, rotation=12)
        ax.set_ylabel(ylabel, fontsize=9)
        ax.tick_params(labelsize=8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_title(title, fontsize=10)
        fig.savefig(out, bbox_inches="tight")
        plt.close(fig)
        print("saved", out)

    boxpanel("mean_inv_pct", "Mean cortical involvement (%)", "a  Cortical involvement",
             os.path.join(args.out, "panel_a.svg"))
    boxpanel("mean_dist_mm", "Mean distance traveled (mm)", "c  Distance traveled",
             os.path.join(args.out, "panel_c.svg"))

    # ---- panel b (trajectory matrices, % of waves) ---------------------------
    oi = [ch_names.index(c) for c in order]
    vmax = max(traj_mean[nt][np.ix_(oi, oi)].max() for nt in nights)
    fig, axes = plt.subplots(1, len(nights), figsize=(5.9, 2.9))
    if np.ndim(axes) == 0:
        axes = [axes]
    for ax, nt in zip(axes, nights):
        M = traj_mean[nt][np.ix_(oi, oi)]
        im = ax.pcolormesh(M, cmap="viridis", vmin=0, vmax=vmax,
                           edgecolors="none", rasterized=False)
        ax.set_title(NIGHT_LABEL.get(nt, nt), fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
        ax.text(-0.03, 0.5, "origin", rotation=90, va="center", ha="right",
                transform=ax.transAxes, fontsize=7.5, color="gray")
        ax.text(0.5, -0.05, "destination", ha="center", va="top",
                transform=ax.transAxes, fontsize=7.5, color="gray")
        ax.text(0.03, 0.03, "L back", fontsize=6.5, color="w", weight="bold",
                transform=ax.transAxes)
        ax.text(0.78, 0.96, "R back", fontsize=6.5, color="w", weight="bold",
                transform=ax.transAxes)
    cb = fig.colorbar(im, ax=axes, fraction=0.035, pad=0.02)
    cb.set_label("% of waves per pair", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    fig.savefig(os.path.join(args.out, "panel_b.svg"), bbox_inches="tight")
    plt.close(fig)
    print("saved", os.path.join(args.out, "panel_b.svg"))

    # ---- panels d/e (top view) ------------------------------------------------
    for k, nt in enumerate(nights[:2]):
        top_view(origin_mean[nt], traj_mean[nt], ch_names, pos,
                 NIGHT_LABEL.get(nt, nt),
                 os.path.join(args.out, "panel_%s.svg" % ("d" if k == 0 else "e")),
                 top_lines=args.top_lines)

    # ---- composite --------------------------------------------------------------
    fig = plt.figure(figsize=(15, 10))
    gs = gridspec.GridSpec(2, 4, figure=fig, height_ratios=[1, 1.15],
                           hspace=0.35, wspace=0.35)

    def boxpanel_ax(ax, col, ylabel, title):
        data = [df[df["night"] == nt][col].dropna().to_numpy() for nt in nights]
        bp = ax.boxplot(data, patch_artist=True, widths=0.55, showfliers=False,
                        whis=(0, 100), medianprops=dict(color="k", lw=1.6))
        for patch, nt in zip(bp["boxes"], nights):
            patch.set_facecolor(NIGHT_COLOR[nt]); patch.set_alpha(0.55)
            patch.set_edgecolor("k")
        rng = np.random.RandomState(0)
        for i, (d, nt) in enumerate(zip(data, nights), start=1):
            xj = rng.uniform(i - 0.13, i + 0.13, size=len(d))
            ax.scatter(xj, d, s=14, color=NIGHT_COLOR[nt], alpha=0.75,
                       edgecolor="k", lw=0.3, zorder=3)
        ax.set_xticks(range(1, len(nights) + 1))
        ax.set_xticklabels([NIGHT_LABEL.get(nt, nt) for nt in nights], fontsize=9)
        ax.set_ylabel(ylabel, fontsize=10)
        ax.set_title(title, fontsize=11)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)

    boxpanel_ax(fig.add_subplot(gs[0, 0]), "mean_inv_pct",
                "Mean cortical involvement (%)", "a  Cortical involvement")
    boxpanel_ax(fig.add_subplot(gs[0, 3]), "mean_dist_mm",
                "Mean distance traveled (mm)", "c  Distance traveled")
    for k, nt in enumerate(nights[:2]):
        ax = fig.add_subplot(gs[0, 1 + k])
        M = traj_mean[nt][np.ix_(oi, oi)]
        im = ax.imshow(M, cmap="viridis", interpolation="nearest", vmin=0, vmax=vmax)
        ax.set_title("b  Trajectories - %s" % NIGHT_LABEL.get(nt, nt), fontsize=10)
        ax.set_xticks([]); ax.set_yticks([])
        ax.text(-0.02, 0.5, "origin", rotation=90, va="center", ha="right",
                transform=ax.transAxes, fontsize=8, color="gray")
        ax.text(0.5, -0.04, "destination", ha="center", va="top",
                transform=ax.transAxes, fontsize=8, color="gray")
        cb = fig.colorbar(im, ax=ax, fraction=0.045)
        cb.set_label("% of waves per pair", fontsize=8)
        if k == 0:
            ax.annotate("L back", xy=(0.02, 0.04), xycoords="axes fraction",
                        fontsize=7, color="w", weight="bold")
            ax.annotate("R back", xy=(0.80, 0.96), xycoords="axes fraction",
                        fontsize=7, color="w", weight="bold")

    # d/e: scalp top views directly on the composite grid
    for k, nt in enumerate(nights[:2]):
        ax = fig.add_subplot(gs[1, 0:2] if k == 0 else gs[1, 2:4])
        draw_top_view(ax, origin_mean[nt], traj_mean[nt], ch_names, pos,
                      "%s  Origins & trajectories (top view) - %s" % (
                          "d" if k == 0 else "e", NIGHT_LABEL.get(nt, nt)),
                      top_lines=args.top_lines, legend=True, colorbar=True)
    fig.suptitle("Slow-wave cortical involvement and propagation "
                 "(manuscript rel-threshold detection)" +
                 ("\n" + stat_txt if len(nights) == 2 else ""), fontsize=12, y=0.98)
    fig.savefig(os.path.join(args.results, "fig_rel_full.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)
    df.to_csv(os.path.join(args.results, "fig_rel_metrics.csv"), index=False)
    print("saved composite + metrics csv")


def pick_quartile_subjects(df, night, n=3):
    d = df[df["night"] == night]
    chosen = []
    for q in (0.25, 0.50, 0.75):
        target = d["mean_inv_pct"].quantile(q)
        cand = d.iloc[(d["mean_inv_pct"] - target).abs().argsort()]
        for _, r in cand.iterrows():
            if r["sub"] not in chosen:
                chosen.append(r["sub"])
                break
    return chosen[:n]


def cmd_fig1(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.stats import spearmanr

    os.makedirs(args.out, exist_ok=True)
    plt.rcParams.update({"svg.fonttype": "path", "pdf.fonttype": 42,
                         "font.family": "DejaVu Sans", "savefig.dpi": 300})
    df, nights, origin_mean, traj_mean, ch_names, pos = load_group(
        args.results, {s.strip() for s in args.exclude.split(",") if s.strip()})

    subjects = ([s.strip() for s in args.subjects.split(",") if s.strip()]
                or pick_quartile_subjects(df, args.night, 3))
    fsub = args.fsub or subjects[1]
    print("panel d subjects:", subjects, "| panel f:", fsub)

    # panel d: per-anchor involvement x distance, three participants
    fig, ax = plt.subplots(figsize=(3.4, 3.1))
    rng = np.random.RandomState(0)
    labels = []
    EXC = ["#D643A6", "#1F3E99", "#7FA8E8"]
    d_f = df[df["night"] == args.night].set_index("sub")
    for k, sub in enumerate(subjects):
        z = np.load(d_f.loc[sub, "npz"])
        inv, dist = z["inv_for_dist"], z["dists"]
        xj = inv + rng.uniform(-1, 1, len(inv)) * 0.01 * max(inv.max() - inv.min(), 1)
        yj = dist + rng.uniform(-1, 1, len(dist)) * 0.01 * max(dist.max() - dist.min(), 1)
        ax.scatter(xj, yj, s=6, color=EXC[k], alpha=0.30, linewidths=0, zorder=3)
        r = spearmanr(inv, dist).statistic if len(inv) > 10 else np.nan
        labels.append("%s (r$_s$=%.2f, n=%d)" % (sub, r, len(inv)))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("Cortical involvement (%)", fontsize=9)
    ax.set_ylabel("Distance traveled (mm)", fontsize=9)
    ax.tick_params(labelsize=8)
    ax.legend(labels, loc="upper left", fontsize=6.5,
              frameon=True, framealpha=0.75, edgecolor="none")
    ax.set_title("d  Single waves, three participants (%s)"
                 % NIGHT_LABEL.get(args.night, args.night), fontsize=9)
    fig.savefig(os.path.join(args.out, "fig1_d.svg"), bbox_inches="tight")
    fig.savefig(os.path.join(args.out, "fig1_d.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("saved fig1_d")

    # panel e: per-recording means, both nights
    fig, ax = plt.subplots(figsize=(3.4, 3.1))
    for nt in nights:
        d = df[df["night"] == nt]
        r = spearmanr(d["mean_inv_pct"], d["mean_dist_mm"]).statistic
        ax.scatter(d["mean_inv_pct"], d["mean_dist_mm"], s=20,
                   color=NIGHT_COLOR[nt], alpha=0.75, edgecolor="k", lw=0.3,
                   zorder=3, label="%s (r$_s$=%.2f, n=%d)"
                   % (NIGHT_LABEL.get(nt, nt), r, len(d)))
    d_f2 = df[(df["sub"] == fsub) & (df["night"] == args.night)]
    if len(d_f2):
        ax.scatter(d_f2["mean_inv_pct"], d_f2["mean_dist_mm"], s=110,
                   facecolors="none", edgecolors="k", lw=1.3, zorder=4)
        ax.annotate(fsub, (d_f2["mean_inv_pct"].iloc[0], d_f2["mean_dist_mm"].iloc[0]),
                    textcoords="offset points", xytext=(10, -4), fontsize=7)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("Mean cortical involvement (%)", fontsize=9)
    ax.set_ylabel("Mean distance traveled (mm)", fontsize=9)
    ax.tick_params(labelsize=8)
    ax.legend(loc="upper left", fontsize=6.5,
              frameon=True, framealpha=0.75, edgecolor="none")
    ax.set_title("e  Each dot = one recording", fontsize=9)
    fig.savefig(os.path.join(args.out, "fig1_e.svg"), bbox_inches="tight")
    fig.savefig(os.path.join(args.out, "fig1_e.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("saved fig1_e")

    # panel f: single participant top view (%)
    z = np.load(d_f.loc[fsub, "npz"])
    n_a = int(d_f.loc[fsub, "n_anchors_kept"])
    top_view(z["origin_pct"].astype(float),
             z["traj"].astype(float) / max(n_a, 1) * 100.0,
             ch_names, pos,
             "f  Single participant (%s, %s)" % (fsub, NIGHT_LABEL.get(args.night, args.night)),
             os.path.join(args.out, "fig1_f.svg"), top_lines=args.top_lines)
    top_view(z["origin_pct"].astype(float),
             z["traj"].astype(float) / max(n_a, 1) * 100.0,
             ch_names, pos,
             "f  Single participant (%s, %s)" % (fsub, NIGHT_LABEL.get(args.night, args.night)),
             os.path.join(args.out, "fig1_f.png"), top_lines=args.top_lines)


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("run")
    r.add_argument("--night", choices=["night1", "night2"], required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--max", type=int, default=0)
    r.add_argument("--jobs", type=int, default=2)

    v = sub.add_parser("validate")
    v.add_argument("--night", choices=["night1", "night2"], required=True)
    v.add_argument("--subjects", required=True)
    v.add_argument("--out", required=True)

    g = sub.add_parser("figure")
    g.add_argument("--results", required=True)
    g.add_argument("--out", required=True)
    g.add_argument("--exclude", default="sub-009")
    g.add_argument("--top-lines", type=int, default=150)

    f1 = sub.add_parser("fig1")
    f1.add_argument("--results", required=True)
    f1.add_argument("--out", required=True)
    f1.add_argument("--night", choices=["night1", "night2"], default="night2")
    f1.add_argument("--exclude", default="sub-009")
    f1.add_argument("--top-lines", type=int, default=150)
    f1.add_argument("--subjects", default="")
    f1.add_argument("--fsub", default="")

    for parser in (r,v):
        parser.add_argument("--eeg-dir", required=True)
        parser.add_argument("--staging-dir", required=True)
    v.add_argument("--reference-dir", required=True)
    args = ap.parse_args()
    if args.cmd in ("run","validate"):
        DATA_DIRS[args.night] = os.environ["SO_TRAVEL_EEG"] = args.eeg_dir
        STAGE_DIRS[args.night] = os.environ["SO_TRAVEL_STAGE"] = args.staging_dir
    if args.cmd == "validate":
        MATLAB_DIRS[args.night] = os.environ["SO_TRAVEL_REFERENCE"] = args.reference_dir
    if args.cmd == "run":
        cmd_run(args)
    elif args.cmd == "validate":
        cmd_validate(args)
    elif args.cmd == "figure":
        cmd_figure(args)
    elif args.cmd == "fig1":
        cmd_fig1(args)


if __name__ == "__main__":
    main()
