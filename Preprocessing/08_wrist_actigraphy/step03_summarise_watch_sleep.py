"""Summarise a single night's binary sleep/wake predictions at 30-s resolution."""
import argparse
import csv
import sys
from pathlib import Path


def sleep_statistics(stages):
    if not stages or any(stage not in (0, 1) for stage in stages):
        raise ValueError("Expected a nonempty sequence of 0 (wake) and 1 (sleep).")
    sleep_epochs = sum(stages)
    if not sleep_epochs:
        return 0.0, None, None
    first = stages.index(1)
    last = len(stages) - 1 - stages[::-1].index(1)
    return sleep_epochs / 2, (last - first + 1 - sleep_epochs) / 2, first / 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions", type=Path, help="Headerless one-column CSV, one night only.")
    args = parser.parse_args()
    with args.predictions.open(encoding="utf-8-sig", newline="") as stream:
        stages = []
        for row_number, row in enumerate(csv.reader(stream), 1):
            try:
                if len(row) != 1 or float(row[0]) not in (0, 1):
                    raise ValueError
                stages.append(int(float(row[0])))
            except ValueError:
                parser.error(f"Expected a single binary prediction on row {row_number}.")
    if not stages:
        parser.error("The file has no epochs.")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["TST_min", "WASO_min", "SOL_min"])
    writer.writerow("n/a" if x is None else x for x in sleep_statistics(stages))


if __name__ == "__main__":
    main()
