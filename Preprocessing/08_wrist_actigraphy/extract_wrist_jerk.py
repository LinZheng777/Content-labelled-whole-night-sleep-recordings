"""Export mean wrist jerk magnitude every 0.5 s from aligned 20-Hz XYZ data."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def mean_jerk(xyz):
    if xyz.ndim != 2 or xyz.shape[1] != 3 or len(xyz) < 10 or not np.isfinite(xyz).all():
        raise ValueError("Expected at least 10 finite rows with three axes.")
    axes_4hz = xyz[::5]
    jerk = np.gradient(axes_4hz, 0.25, axis=0)
    magnitude = np.linalg.norm(jerk, axis=1)
    n_windows = len(xyz) // 10
    return magnitude[:2 * n_windows].reshape(n_windows, 2).mean(axis=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_csv", type=Path)
    parser.add_argument("output_csv", type=Path)
    parser.add_argument("--axes", nargs=3, default=["x", "y", "z"], metavar=("X", "Y", "Z"))
    args = parser.parse_args()
    if args.input_csv.resolve() == args.output_csv.resolve():
        parser.error("Choose a separate output file.")
    table = pd.read_csv(args.input_csv, usecols=args.axes)
    values = mean_jerk(table[args.axes].to_numpy(dtype=float))
    pd.DataFrame({"onset_s": np.arange(len(values)) / 2, "mean_jerk_magnitude": values}).to_csv(
        args.output_csv, index=False
    )


if __name__ == "__main__":
    main()
