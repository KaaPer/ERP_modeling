"""Daily accelerometer statistics for the automatically excluded days only (robustness check).

Uses compare_erp.py unchanged (imported, nothing is modified). Only the "acc" comparison is
computed, only for the excluded days plus control days, with the same filter window as in the
full run (the day and its directly adjacent available days). No plots.

Reads:   DATA_DIR (read only), <output_dir>/all/period/acc_daily_stats.csv and acc_excluded_days.csv
Writes:  <output_dir>/robustness/acc_daily_stats_excluded.csv (new folder, refuses to overwrite)

Usage (in the folder of compare_erp.py):
  python -m evaluation.robustness_excluded_days
"""
import csv
import sys

import numpy as np
import pandas as pd

from evaluation import compare_erp as ce

RUN_DIR = ce.OUT_DIR / "all" / "period"                  # existing full run (only read)
OUT_DIR = ce.OUT_DIR / "robustness"
OUT_FILE = OUT_DIR / "acc_daily_stats_excluded.csv"
CONTROL_DAYS = ["2026-04-17", "2026-01-15"]              # retained days, must reproduce the full run
TOL = 1e-6                                               # relative tolerance of the control check


def window_for(day, ok_names):
    """Same rule as compare_erp.run_all: the day and its available neighbours at most one day away."""
    i = ok_names.index(day)
    return [x for x in ok_names[max(0, i - 1):i + 2]
            if abs((np.datetime64(x) - np.datetime64(day)).astype(int)) <= 1]


def main():
    if OUT_FILE.exists():
        sys.exit(f"{OUT_FILE} exists, not overwriting (delete or rename it first)")

    cfg = ce.COMPARISONS["acc"]
    entries = {n: ce.FILES[n] for n in cfg["series"]}
    excluded = pd.read_csv(RUN_DIR / "acc_excluded_days.csv")["day"].tolist()
    targets = excluded + CONTROL_DAYS

    # same set of available days as the full run (no manual exclusions there)
    ok, _ = ce.available_days(ce.find_days(None), entries)
    ok_names = [d.name for d in ok]
    missing = [d for d in targets if d not in ok_names]
    if missing:
        sys.exit(f"days not available: {missing}")

    rows = []
    for day in targets:
        win = window_for(day, ok_names)
        print(f"===== {day}  (window {win[0]} ... {win[-1]}) =====")
        t, data = ce.load_and_align([ce.DATA_DIR / d for d in win], entries)
        mjd = (np.datetime64(day) - np.datetime64("1858-11-17")).astype(int)
        keep = (t >= mjd - 1e-9) & (t <= mjd + 1 + 1e-9)
        r = ce.run_comparison("acc", cfg, t, data, OUT_DIR, f"{day}", plots=False, keep=keep)
        rows += [{"day": day, **x} for x in r]

    # control: retained days must match the full run exactly
    ref = pd.read_csv(RUN_DIR / "acc_daily_stats.csv").set_index(["day", "difference", "axis"])
    new = pd.DataFrame(rows).set_index(["day", "difference", "axis"])
    ctrl = new.loc[CONTROL_DAYS, "rms_diff"]
    dev = (ctrl / ref.loc[ctrl.index, "rms_diff"] - 1).abs().max()
    print(f"\ncontrol days: max relative deviation from the full run {dev:.2e}")
    if dev > TOL:
        sys.exit("control check failed, nothing written")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_rows = [r for r in rows if r["day"] in excluded]
    with open(OUT_FILE, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(out_rows[0]))
        writer.writeheader()
        writer.writerows(out_rows)
    print(f"saved {OUT_FILE} ({len(excluded)} days, values in m/s²)")

    # evaluation: 327 days vs. 341 days, radial axis
    base = ref.reset_index()
    for label, d in [("327 days", base), ("341 days", pd.concat([base, pd.DataFrame(out_rows)]))]:
        z = d[d.axis == "z"].pivot(index="day", columns="difference", values="rms_diff") / ce.UNIT
        rel = z.sub(z["ACC − CERES-clim"], axis=0).div(z["ACC − CERES-clim"], axis=0) * 100
        yearly = (z**2).mean().pow(0.5)
        print(f"\n{label}")
        print("  yearly RMS z [nm/s²]:", yearly.round(3).to_dict())
        print("  change of yearly RMS [%]:", ((yearly / yearly["ACC − CERES-clim"] - 1) * 100).round(1).to_dict())
        print("  mean daily change [%]:", rel.mean().round(1).to_dict())
        print("  best in z:", z.idxmin(axis=1).value_counts().to_dict())
        print("  better than clim:", (rel < 0).sum().to_dict())
        jan = rel[rel.index.str.startswith("2026-01")]
        print(f"  January: {len(jan)} days, mean daily change [%]:", jan.mean().round(1).to_dict())


if __name__ == "__main__":
    main()
