"""Summarise a whole-night hypnogram (one 30-second epoch per row)."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import yasa

STAGES = ("W", "N1", "N2", "N3", "REM")

def summarise(stages):
    x = np.asarray(stages, dtype=float)
    if x.ndim != 1 or not x.size or not np.isin(x, range(5)).all():
        raise ValueError("Expected one stage per epoch: 0=W, 1=N1, 2=N2, 3=N3, 4=REM.")
    x = x.astype(int)
    if not np.any(x):
        raise ValueError("The recording contains no sleep epochs.")
    result = dict(yasa.Hypnogram(np.array(STAGES)[x].tolist(), freq="30s").sleep_statistics())
    # Complete, non-overlapping 600-s windows. Variance of durations in seconds squared.
    windows = x[:len(x)//20*20].reshape(-1, 20)
    for k, label in enumerate(STAGES):
        indices = np.flatnonzero(x == k)
        if k:
            result["Lat_"+label] = indices[0]/2 if len(indices) else np.nan
        durations = (windows == k).sum(axis=1)*30
        result[("WWV","WN1V","WN2V","WN3V","WRV")[k]] = durations.var() if durations.size else np.nan
        exits = x[1:][(x[:-1] == k) & (x[1:] != k)]
        for j, target in enumerate(STAGES):
            if j != k:
                result[f"P_{label}_to_{target}"] = np.mean(exits == j) if exits.size else np.nan
    sleep = np.flatnonzero(x)
    trimmed = x[sleep[0]:sleep[-1]+1]
    bounds = np.flatnonzero(np.diff(np.r_[False, trimmed == 0, False]))
    wake_lengths = bounds[1::2]-bounds[::2]
    result["NWB"] = (wake_lengths >= 4).sum()  # at least four consecutive 30-second wake epochs
    result["NWB_5min"] = (wake_lengths >= 10).sum()  # supplied historical script
    result["NSB"] = 1 + (wake_lengths > 4).sum()
    return result

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--column", help="Named stage column. Default: one headerless numeric column.")
    args = parser.parse_args()
    table = pd.read_csv(args.csv, header=0 if args.column else None, skip_blank_lines=False)
    if not args.column and table.shape[1] != 1:
        parser.error("Use --column for a CSV with multiple columns.")
    result = summarise(table[args.column] if args.column else table.iloc[:, 0])
    if args.csv.resolve() == args.output.resolve():
        parser.error("Choose a separate output file.")
    pd.DataFrame([result]).to_csv(args.output, index=False)
