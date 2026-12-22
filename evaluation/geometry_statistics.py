"""Geometry statistics for the thesis text, all from the daily geometry file.

Collects the beta-angle numbers quoted in the thesis that are not produced by beta_improvement.py or
scale_factor.py, so they come from the same daily beta as everything else
(daily_geometry.csv from argument_of_latitude.py --geometry):

  period       |beta| range, eclipse threshold arcsin(R/r), eclipse-free date ranges, monthly maximum |beta|
  methods      correlation of |beta| and solar declination over the evaluated accelerometer days
  erp          Pearson correlation of the daily RMS of each ERP-only difference with |beta| (all ERP days),
               monthly mean RMS per difference and monthly mean |beta|
  acc          monthly number of evaluated days, mean |beta| and mean declination (Table residuals_month)
  days         beta, declination and eclipse flag of the example days

Reads <output_dir>/all/period/{daily_geometry,erp_daily_stats,acc_daily_stats}.csv; acc_daily_stats.csv
contains the evaluated days only (excluded days are left out by compare_erp.py --all).
Writes <output_dir>/all/period/geometry_statistics.txt (the console output) and geometry_monthly.csv.

Usage:
    python -m evaluation.geometry_statistics
    python -m evaluation.geometry_statistics --axis x --days 2026-01-15 2026-04-17
"""
import argparse

import numpy as np
import pandas as pd

from evaluation import argument_of_latitude as aol
from evaluation import compare_erp as ce

PERIOD_DIR = ce.OUT_DIR / "all" / "period"
ERP_DAILY = PERIOD_DIR / "erp_daily_stats.csv"
ACC_DAILY = PERIOD_DIR / "acc_daily_stats.csv"
EXAMPLE_DAYS = ["2026-01-15", "2026-04-17"]      # example days of the thesis figures


def read(path, hint):
    if not path.exists():
        raise SystemExit(f"{path} not found, run {hint} first")
    return pd.read_csv(path, dtype={"day": str})


def runs(days):
    """Consecutive calendar days -> list of (first, last)."""
    d = pd.to_datetime(pd.Series(sorted(days)))
    group = (d.diff() != pd.Timedelta(days=1)).cumsum()
    return [(g.iloc[0].date().isoformat(), g.iloc[-1].date().isoformat()) for _, g in d.groupby(group)]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--axis", default="z", choices=ce.AXES, help="axis of the ERP-only differences")
    parser.add_argument("--days", nargs="+", default=EXAMPLE_DAYS, help="example days YYYY-MM-DD")
    args = parser.parse_args()

    geo = read(aol.GEOMETRY_CSV, "argument_of_latitude.py --geometry")
    geo["month"] = geo["day"].str[:7]
    erp = read(ERP_DAILY, "compare_erp.py --all")
    acc = read(ACC_DAILY, "compare_erp.py --all")
    acc_days = set(acc["day"])
    erp = erp[erp["axis"] == args.axis].merge(geo, on="day", how="inner")
    ev = geo[geo["day"].isin(acc_days)]
    missing = sorted(acc_days - set(geo["day"]))
    out = []
    say = out.append

    # ---- period
    threshold = np.degrees(np.arcsin(aol.R_EARTH / geo["radius"]))
    say(f"geometry: {len(geo)} days, {geo['day'].min()} .. {geo['day'].max()}; "
        f"evaluated accelerometer days: {len(ev)}" + (f" (not in geometry file: {', '.join(missing)})" if missing else ""))
    say(f"|beta|: {geo['abs_beta'].min():.1f} .. {geo['abs_beta'].max():.1f} deg (all days), "
        f"{ev['abs_beta'].min():.1f} .. {ev['abs_beta'].max():.1f} deg (evaluated days)")
    say(f"eclipse threshold arcsin(R/r): {threshold.min():.2f} .. {threshold.max():.2f} deg "
        f"(mean orbit radius {geo['radius'].min() / 1e3:.1f} .. {geo['radius'].max() / 1e3:.1f} km)")
    free = geo.loc[geo["eclipse"] == 0, "day"]
    say("eclipse-free days: " + ", ".join(f"{a} .. {b}" for a, b in runs(free))
        + f"  ({len(free)} days, {int((ev['eclipse'] == 0).sum())} evaluated)")
    say("")

    # ---- methods
    r_bd = np.corrcoef(ev["abs_beta"], ev["declination"])[0, 1]
    say(f"correlation |beta| vs. declination over {len(ev)} evaluated days: r = {r_bd:.2f}")
    say("")

    # ---- erp
    say(f"ERP-only differences, axis {args.axis}, {erp['day'].nunique()} days: "
        f"Pearson correlation of the daily RMS with |beta|")
    differences = list(dict.fromkeys(erp["difference"]))
    for d in differences:
        s = erp[erp["difference"] == d]
        say(f"  {d:<34} r = {np.corrcoef(s['rms_diff'], s['abs_beta'])[0, 1]:+.2f}")
    say("")

    # ---- monthly table
    monthly = geo.groupby("month").agg(max_abs_beta=("abs_beta", "max"),
                                       eclipse_free_days=("eclipse", lambda e: int((e == 0).sum())))
    e_month = erp.groupby("month")
    monthly["erp_days"] = e_month["day"].nunique()
    monthly["erp_abs_beta"] = erp.drop_duplicates("day").groupby("month")["abs_beta"].mean()
    for d in differences:
        monthly[f"rms {d}"] = erp[erp["difference"] == d].groupby("month")["rms_diff"].mean() / ce.UNIT
    a_month = ev.groupby("month")
    monthly["acc_days"] = a_month["day"].count()
    monthly["acc_abs_beta"] = a_month["abs_beta"].mean()
    monthly["acc_declination"] = a_month["declination"].mean()
    monthly["acc_days"] = monthly["acc_days"].fillna(0).astype(int)

    say(f"monthly, ERP-only (all days): mean RMS per difference [{ce.UNIT_LABEL}] and mean |beta| [deg]")
    head = f"  {'month':<8}{'days':>5}{'|beta|':>8}" + "".join(f"{d.split(' − ')[0].replace('_ERP', ''):>13}"
                                                            for d in differences)
    say(head + "   (minus " + ", ".join(d.split(" − ")[1].replace("_ERP", "") for d in differences) + ")")
    for m, row in monthly.iterrows():
        say(f"  {m:<8}{row['erp_days']:>5.0f}{row['erp_abs_beta']:>8.1f}"
            + "".join(f"{row[f'rms {d}']:>13.2f}" for d in differences))
    say("")
    say("monthly, evaluated accelerometer days (Table residuals_month): days, mean |beta|, mean declination [deg], "
        "max |beta| and eclipse-free days (all days)")
    say(f"  {'month':<8}{'days':>5}{'|beta|':>8}{'decl.':>8}{'max':>8}{'free':>6}")
    for m, row in monthly.iterrows():
        say(f"  {m:<8}{int(row['acc_days']):>5d}{row['acc_abs_beta']:>8.1f}{row['acc_declination']:>+8.1f}"
            f"{row['max_abs_beta']:>8.1f}{int(row['eclipse_free_days']):>6d}")
    say(f"  {'all':<8}{len(ev):>5d}")
    say("")

    # ---- example days
    say("example days")
    for day in args.days:
        g = geo[geo["day"] == day]
        if g.empty:
            say(f"  {day}: not in geometry file")
            continue
        g = g.iloc[0]
        say(f"  {day}: beta {g['beta']:+.1f} deg, |beta| {g['abs_beta']:.1f} deg, declination "
            f"{g['declination']:+.1f} deg, {'eclipsed' if g['eclipse'] else 'eclipse-free'}"
            + ("" if day in acc_days else ", not evaluated"))

    text = "\n".join(out)
    print(text)
    (PERIOD_DIR / "geometry_statistics.txt").write_text(text + "\n")
    monthly.round(4).to_csv(PERIOD_DIR / "geometry_monthly.csv")
    print(f"\nsaved {PERIOD_DIR / 'geometry_statistics.txt'}, {PERIOD_DIR / 'geometry_monthly.csv'}")


if __name__ == "__main__":
    main()
