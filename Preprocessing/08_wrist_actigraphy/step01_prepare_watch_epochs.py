"""Prepare half-second jerk power features for one participant and night."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import periodogram


def epoch_features(xyz):
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not np.isfinite(xyz).all():
        raise ValueError("Expected three finite acceleration columns.")
    if not len(xyz) or len(xyz) % 600:
        raise ValueError("Input must contain complete 30-s epochs at 20 Hz.")
    jerk = np.linalg.norm(np.gradient(xyz[::5], 0.25, axis=0), axis=1)
    # Non-overlapping half-second windows at 4 Hz contain two samples.
    freq, psd = periodogram(jerk.reshape(-1, 2), fs=4, window="boxcar",
                            detrend=False, scaling="density", axis=1)
    return (psd.sum(axis=1) * (freq[1]-freq[0])).reshape(-1, 60)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("motion", type=Path, help="Aligned 20-Hz CSV with x,y,z, including the pre-sleep hour.")
    p.add_argument("staging", type=Path, help="Overnight-only CSV with a stage column coded 0 to 4.")
    p.add_argument("output", type=Path)
    args = p.parse_args()
    if args.output.resolve() in (args.motion.resolve(), args.staging.resolve()):
        p.error("Choose a separate output file.")
    x = pd.read_csv(args.motion)[["x","y","z"]].to_numpy(dtype=float)
    stage = pd.read_csv(args.staging)["stage"].to_numpy()
    if not len(stage) or not np.isin(stage,range(5)).all() or len(x) != (120+len(stage))*600:
        p.error("Supply the exact pre-sleep hour followed by the scored overnight epochs.")
    features = epoch_features(x)
    data = pd.DataFrame(features, columns=[f"feature_{i:02d}" for i in range(1,61)])
    data.insert(0, "stage", np.r_[np.zeros(120,dtype=int),stage])
    data.insert(0, "presleep", np.arange(len(data)) < 120)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(args.output, index=False)
