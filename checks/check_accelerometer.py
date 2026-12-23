"""Check a GROOPS accelerometer file (text format) for missing days, incomplete days and gaps.

Convert the binary file first with GROOPS FileConvert (.dat -> .txt).

Usage:
    python -m checks.check_accelerometer <data_dir>/Grace_Acc/gracefo1_accelerometer_2026-05.txt
    python -m checks.check_accelerometer <file> --start 2026-05-01 --end 2026-05-31 --min-coverage 0.95 --gap 60
"""
import argparse
from pathlib import Path

import numpy as np

MJD_EPOCH = np.datetime64("1858-11-17")


def read_epochs(path):
    """MJD of all data lines (lines with a numeric first column and at least 4 columns)."""
    t = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            tokens = line.split()
            if len(tokens) < 4:   # header line, type line, epoch count
                continue
            try:
                t.append(float(tokens[0]))
            except ValueError:
                continue
    return np.array(t)


def mjd_to_str(mjd, unit="s"):
    return str(MJD_EPOCH + np.timedelta64(int(round(mjd * 86400)), "s")).replace("T", " ")[: 10 if unit == "D" else 19]


def date_to_mjd(date):
    return int((np.datetime64(date) - MJD_EPOCH).astype(int))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("file", type=Path)
    parser.add_argument("--start", help="first day to check (YYYY-MM-DD), default: first day in file")
    parser.add_argument("--end", help="last day to check (YYYY-MM-DD), default: last day in file")
    parser.add_argument("--min-coverage", type=float, default=0.95, help="days below this fraction count as incomplete")
    parser.add_argument("--gap", type=float, default=60.0, help="report gaps longer than this [s]")
    args = parser.parse_args()

    t = np.sort(read_epochs(args.file))
    if len(t) < 2:
        raise SystemExit(f"no data found in {args.file}")
    dt = np.median(np.diff(t)) * 86400
    expected = round(86400 / dt)

    first = date_to_mjd(args.start) if args.start else int(np.floor(t[0]))
    last = date_to_mjd(args.end) if args.end else int(np.floor(t[-1] - 1e-9))
    days = np.floor(t + 1e-9).astype(int)
    counts = {d: int(n) for d, n in zip(*np.unique(days, return_counts=True))}

    print(f"file      {args.file}")
    print(f"epochs    {len(t)}, {mjd_to_str(t[0])} ... {mjd_to_str(t[-1])}")
    print(f"sampling  {dt:.3f} s -> {expected} epochs per full day\n")

    missing, incomplete = [], []
    print(f"{'day':<12} {'MJD':>6} {'epochs':>7} {'coverage':>9}")
    for d in range(first, last + 1):
        n = counts.get(d, 0)
        cov = n / expected
        flag = "  MISSING" if n == 0 else ("  incomplete" if cov < args.min_coverage else "")
        print(f"{mjd_to_str(d, 'D'):<12} {d:>6} {n:>7} {cov:>8.1%}{flag}")
        if n == 0:
            missing.append(d)
        elif cov < args.min_coverage:
            incomplete.append(d)

    # gaps within the checked period
    sel = (t >= first) & (t < last + 1)
    ts = t[sel]
    steps = np.diff(ts) * 86400
    gaps = [f"  {mjd_to_str(ts[i])} ... {mjd_to_str(ts[i + 1])}  ({steps[i] / 3600:.2f} h)"
            for i in np.where(steps > args.gap)[0]]
    if len(ts):   # gaps at the start and end of the checked period
        if ts[0] - first > args.gap / 86400:
            gaps.insert(0, f"  start of period ... {mjd_to_str(ts[0])}  ({(ts[0] - first) * 24:.2f} h)")
        if last + 1 - ts[-1] > args.gap / 86400:
            gaps.append(f"  {mjd_to_str(ts[-1])} ... end of period  ({(last + 1 - ts[-1]) * 24:.2f} h)")
    print(f"\ngaps longer than {args.gap:g} s: {len(gaps)}")
    for line in gaps:
        print(line)

    print(f"\nsummary: {last - first + 1} days, {len(missing)} missing, {len(incomplete)} incomplete "
          f"(< {args.min_coverage:.0%})")
    bad = [mjd_to_str(d, "D") for d in sorted(missing + incomplete)]
    if bad:
        print("for evaluation/compare_erp.py (COMPARISONS):  \"exclude_days\": [" + ", ".join(f'"{d}"' for d in bad) + "]")


if __name__ == "__main__":
    main()
