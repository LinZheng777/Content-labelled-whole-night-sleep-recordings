"""Compute M10, L5 and RA for a single day of wear-screened hourly magnitudes."""
import argparse
import numpy as np
import pandas as pd


def activity_metrics(hour, acceleration):
    if not np.array_equal(hour, np.arange(24)) or not np.isfinite(acceleration).all():
        raise ValueError("Expected 24 consecutive complete hourly means, labelled 0 through 23.")
    if (acceleration < 0).any():
        raise ValueError("Acceleration magnitudes must be non-negative.")
    m10 = np.convolve(acceleration, np.ones(10)/10, mode="valid").max()
    l5 = np.convolve(acceleration, np.ones(5)/5, mode="valid").min()
    return m10, l5, (m10-l5)/(m10+l5) if m10+l5 else np.nan


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("hourly_csv", help="Columns hour and mean_magnitude, one day in chronological order.")
    args = p.parse_args()
    table = pd.read_csv(args.hourly_csv)
    values = activity_metrics(table.hour, table.mean_magnitude.to_numpy(float))
    print(pd.DataFrame([values], columns=["M10", "L5", "RA"]).to_csv(index=False), end="")
