"""Sampling interval and gaps of GROOPS instrument files (orbit, attitude, accelerometer).

Prints per file the number of epochs, the median sampling interval and the five most frequent
intervals; gaps appear as additional, longer intervals. Text format only: convert binary .dat
files with GROOPS FileConvert first.

Usage:
    python -m checks.check_sampling <data_dir>/Orbit/GRACEFO-1_reducedDynamicOrbit_2026-01-15.txt
    python -m checks.check_sampling <data_dir>/Attitude/GRACEFO-1_attitude_2026-01-*.txt
"""
import argparse
from collections import Counter
from pathlib import Path

import numpy as np


def sampling(path):
    """(epochs, median interval [s], {interval [s]: count} of the five most frequent intervals)."""
    with open(path) as f:
        rows = [line.split() for line in f if not line.startswith("#")]
    n = Counter(len(r) for r in rows).most_common(1)[0][0]   # data rows: most frequent column count
    t = np.array([float(r[0]) for r in rows if len(r) == n])  # epochs [MJD]
    dt = np.round(np.diff(t) * 86400, 3)                      # intervals [s], rounded to 1 ms
    return len(t), float(np.median(dt)), dict(Counter(dt.tolist()).most_common(5))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="+", type=Path, help="GROOPS instrument files in text format")
    args = parser.parse_args()
    for f in args.files:
        epochs, median, intervals = sampling(f)
        print(f"{f}: {epochs} epochs, median {median} s, intervals {intervals}")


if __name__ == "__main__":
    main()
