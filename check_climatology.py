#!/usr/bin/env python3
"""Check whether a GROOPS GriddedDataTimeSeries (text format) is a repeating monthly climatology.

Reads the epochs from the header and hashes every data block, then reports
  - spline degree, number of epochs and fields, covered interval,
  - whether the epochs are monthly nodes (1st of the month, 00:00 UTC),
  - the number of distinct fields per calendar month.
Exactly one distinct field per calendar month -> the same 12 monthly fields
are repeated in every year of the file.

Binary .dat files must be converted to text with GROOPS FileConvert first.
The file is streamed, so multi-GB files need no extra memory.
"""

import argparse
import hashlib
import sys
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from pathlib import Path

from tqdm import tqdm

MJD0 = datetime(1858, 11, 17)
MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
PROGRESS_STEP = 100_000          # lines between progress bar updates
MAX_LISTED = 10                  # deviating fields listed per calendar month


def mjd_to_datetime(mjd):
    return MJD0 + timedelta(seconds=round(mjd * 86400))


def read_epochs(fh):
    """Read spline degree and epochs; leaves fh behind the times block."""
    fh.readline()                                    # groops griddedDataTimeSeries version=...
    header = fh.readline().split()
    spline_degree, n_epochs = int(header[0]), int(header[1])
    for line in fh:
        if line.startswith(b"# times"):
            break
    else:
        raise ValueError("no '# times' block found")
    mjd = []
    while len(mjd) < n_epochs:                       # several values per line possible
        line = fh.readline()
        if not line:
            raise ValueError(f"file ends after {len(mjd)} of {n_epochs} epochs")
        if not line.startswith(b"#"):
            mjd += [float(v) for v in line.split()]
    return spline_degree, [mjd_to_datetime(t) for t in mjd[:n_epochs]]


def hash_fields(fh, size):
    """MD5 of the text of every data block (lines after '# data...')."""
    hashes, h, pending = [], None, 0
    with tqdm(total=size, initial=fh.tell(), unit="B", unit_scale=True, leave=False) as bar:
        for line in fh:
            pending += len(line)
            if pending > PROGRESS_STEP * 20:
                bar.update(pending)
                pending = 0
            if line.startswith(b"# data"):
                if h is not None:
                    hashes.append(h.hexdigest())
                h = hashlib.md5()
            elif h is not None and not line.startswith(b"#"):
                h.update(line)
        bar.update(pending)
    if h is not None:
        hashes.append(h.hexdigest())
    return hashes


def is_monthly(dates):
    """All epochs on the 1st at 00:00 UTC and consecutive months."""
    for a, b in zip(dates, dates[1:]):
        if (b.year * 12 + b.month) - (a.year * 12 + a.month) != 1:
            return False
    return all(d.day == 1 and d.hour == d.minute == d.second == 0 for d in dates)


def check(path):
    with open(path, "rb") as fh:
        spline_degree, dates = read_epochs(fh)
        hashes = hash_fields(fh, path.stat().st_size)

    n_expected = len(dates) - 1 if spline_degree == 0 else len(dates)
    print(f"file: {path}")
    print(f"spline degree {spline_degree}, {len(dates)} epochs, {len(hashes)} fields")
    print(f"covers {dates[0]:%Y-%m-%d_%H-%M-%S} ... {dates[-1]:%Y-%m-%d_%H-%M-%S}")
    if len(hashes) != n_expected:
        print(f"ERROR: expected {n_expected} fields for spline degree {spline_degree}")
        return False

    monthly = is_monthly(dates)
    print(f"epochs monthly (1st of month, 00:00 UTC): {'yes' if monthly else 'no'}")
    print(f"distinct fields: {len(set(hashes))}")
    if not monthly:
        print("-> not a monthly series, per-month check skipped")
        return False

    per_month = defaultdict(list)                    # calendar month -> [(date, hash)]
    for date, h in zip(dates, hashes):               # field k starts at epoch k
        per_month[date.month].append((date, h))
    print("distinct fields per calendar month: "
          + ", ".join(f"{MONTHS[m - 1]} {len({h for _, h in per_month[m]})}" for m in sorted(per_month)))

    ok = len(per_month) == 12
    for m in sorted(per_month):
        common, _ = Counter(h for _, h in per_month[m]).most_common(1)[0]
        deviating = [d for d, h in per_month[m] if h != common]
        if deviating:
            ok = False
            listed = ", ".join(f"{d:%Y}" for d in deviating[:MAX_LISTED])
            more = f" (+{len(deviating) - MAX_LISTED} more)" if len(deviating) > MAX_LISTED else ""
            print(f"  {MONTHS[m - 1]}: {len(deviating)} years differ from the most common field: {listed}{more}")

    if ok:
        print("-> repeating monthly climatology: the same 12 fields in every year")
    else:
        print("-> NOT a pure repeating climatology")
    return ok


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("files", nargs="+", type=Path,
                        help="GROOPS GriddedDataTimeSeries in text format")
    args = parser.parse_args()

    results = []
    for i, path in enumerate(args.files):
        if i:
            print()
        results.append(check(path))
    sys.exit(0 if all(results) else 1)


if __name__ == "__main__":
    main()
