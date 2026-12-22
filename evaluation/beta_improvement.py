"""Improvement of hourly ERP inputs over the CERES climatology as a function of the beta angle.

Reads the daily accelerometer residual statistics of the full run of compare_erp.py
(<output_dir>/all/period/acc_daily_stats.csv) and the daily geometry from argument_of_latitude.py --geometry
(<output_dir>/all/period/daily_geometry.csv: beta, solar declination, eclipse flag), and plots the daily
relative change of the residual RMS (high-pass, z) against |beta|, coloured by month.

Classes for the binned means and the tables: 10 deg bins of |beta| below 60 deg; above, the days are
split by the eclipse flag into eclipsed (|beta| >= 60 deg) and eclipse-free days.
Seasons (boreal): winter declination < -10 deg, equinox |declination| <= 10 deg, summer > 10 deg.

Relative change = (RMS(ACC - model) - RMS(ACC - CERES-clim)) / RMS(ACC - CERES-clim)
negative = model fits the accelerometer better than the climatology.

Usage:
    python -m evaluation.beta_improvement
    python -m evaluation.beta_improvement --months 2025-12 2026-01 2026-05 2026-07 --axis z
"""
import argparse
import csv

import matplotlib.pyplot as plt
import numpy as np

from common import config
from common import plot_style as ps

PLOT_DIR = config.OUTPUT_DIR           # from config.json
GEOMETRY_CSV = PLOT_DIR / "all" / "period" / "daily_geometry.csv"   # argument_of_latitude.py --geometry
MONTHS = ["2025-09", "2025-10", "2025-11", "2025-12", "2026-01", "2026-02",
          "2026-03", "2026-04", "2026-05", "2026-06", "2026-07", "2026-08"]
EXCLUDE_DAYS = []   # exclusions are handled in compare_erp.py
ALL_DAILY = PLOT_DIR / "all" / "period" / "acc_daily_stats.csv"

REFERENCE = "ACC − CERES-clim"
MODELS = {"ACC − CERES-1h": "CERES SYN1deg hourly", "ACC − ERA5-1h": "ERA5 hourly"}
BINS = [0, 10, 20, 30, 40, 50, 60]   # |beta| bins below 60 deg [deg]; above: eclipsed / eclipse-free days
SEASON_DECL = 10.0                   # |declination| limit of the equinox season [deg]
TIMESERIES_MONTHS = ["2025-09", "2026-01", "2026-04", "2026-07"]   # months of the time-series figure


def load_geometry(path):
    """day -> (beta, declination, eclipse) from the daily geometry file."""
    if not path.exists():
        raise SystemExit(f"{path} not found, run argument_of_latitude.py --geometry first")
    return {r["day"]: (float(r["beta"]), float(r["declination"]), bool(int(r["eclipse"])))
            for r in csv.DictReader(open(path))}


def classes(ab, eclipse):
    """(label, mask) per class: |beta| bins below BINS[-1], then eclipsed and eclipse-free days above."""
    out = [(f"{lo}-{hi}", (ab >= lo) & (ab < hi)) for lo, hi in zip(BINS[:-1], BINS[1:])]
    return out + [(f">={BINS[-1]} eclipsed", (ab >= BINS[-1]) & eclipse), ("eclipse-free", ~eclipse)]


def seasons(decl):
    """(label, mask) per boreal season."""
    return [("winter", decl < -SEASON_DECL), ("equinox", np.abs(decl) <= SEASON_DECL),
            ("summer", decl > SEASON_DECL)]


def load_month(month, axis):
    """day -> {difference label: daily RMS} for one month and axis, from the full run (--all),
    where every day is filtered together with its neighbours across month boundaries."""
    if not ALL_DAILY.exists():
        raise SystemExit(f"{ALL_DAILY} not found, run compare_erp.py --all first")
    out = {}
    for r in csv.DictReader(open(ALL_DAILY)):
        if r["day"].startswith(month) and r["axis"] == axis and r["day"] not in EXCLUDE_DAYS:
            out.setdefault(r["day"], {})[r["difference"]] = float(r["rms_diff"])
    return out


def regress(y, columns, names):
    """Least squares y = c0 + sum(c_i * x_i); returns coefficients, standard errors, R², residual RMS."""
    X = np.column_stack([np.ones(len(y))] + columns)
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ coef
    dof = len(y) - X.shape[1]
    s2 = res @ res / dof
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    r2 = 1 - res @ res / ((y - y.mean()) @ (y - y.mean()))
    return dict(zip(["const"] + names, zip(coef, se))), r2, np.sqrt(s2)


def hinge_fit(y, ab, extra=(), extra_names=()):
    """Plateau + linear breakdown: y = a + k * max(0, |beta| - b0) (+ extra terms).
    The knee b0 is found by grid search (20...75 deg, 0.5 deg steps, at least 3 days above b0)."""
    best = None
    for b0 in np.arange(20, 75.01, 0.5):
        if np.sum(ab > b0) < 3:              # breakdown column (nearly) zero -> singular
            continue
        cols = [np.maximum(0, ab - b0)] + list(extra)
        coef, r2, srms = regress(y, cols, ["slope"] + list(extra_names))
        if best is None or r2 > best[1]:
            best = (b0, r2, srms, coef)
    b0, r2, srms, coef = best
    zero = b0 - coef["const"][0] / coef["slope"][0] if coef["slope"][0] > 0 else np.nan
    return b0, coef, r2, srms, zero


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--months", nargs="+", default=MONTHS)
    parser.add_argument("--axis", default="z", choices=["x", "y", "z"])
    parser.add_argument("--timeseries-months", nargs="+", default=TIMESERIES_MONTHS,
                        help="months of the time-series figure (default TIMESERIES_MONTHS)")
    args = parser.parse_args()

    geometry = load_geometry(GEOMETRY_CSV)
    rows = []
    for month in args.months:
        for day, vals in sorted(load_month(month, args.axis).items()):
            if REFERENCE not in vals:
                continue
            if day not in geometry:
                print(f"{day}: not in {GEOMETRY_CSV.name}, skipped")
                continue
            beta, decl, eclipse = geometry[day]
            row = {"month": month, "day": day, "beta": beta, "abs_beta": abs(beta), "declination": decl,
                   "eclipse": int(eclipse), "rms_clim": vals[REFERENCE]}
            for label in MODELS:
                row[label] = (vals[label] - vals[REFERENCE]) / vals[REFERENCE] * 100 if label in vals else np.nan
            rows.append(row)
    if not rows:
        raise SystemExit("no data")

    out_dir = PLOT_DIR / "beta_comparison"
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / f"improvement_vs_beta_{args.axis}.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    months = list(dict.fromkeys(r["month"] for r in rows))
    ab = np.array([r["abs_beta"] for r in rows])
    ecl = np.array([bool(r["eclipse"]) for r in rows])
    dec = np.array([r["declination"] for r in rows])

    # ---- summary
    print(f"axis {args.axis}, {len(rows)} days, months {', '.join(months)}")
    print("relative change of the residual RMS vs. CERES climatology [%] (negative = better)\n")
    for label, name in MODELS.items():
        y = np.array([r[label] for r in rows])
        ok = np.isfinite(y)
        r_corr = np.corrcoef(ab[ok], y[ok])[0, 1]
        print(f"{name}: {ok.sum()} days, mean {y[ok].mean():+.1f} %, better than climatology on "
              f"{(y[ok] < 0).sum()}/{ok.sum()} days, r(|beta|) = {r_corr:.2f}")
        coef, r2, srms = regress(y[ok], [ab[ok]], ["|beta|"])
        print(f"  linear in |beta|: R² = {r2:.2f}, residual RMS {srms:.1f} %, "
              f"{coef['const'][0]:+.1f} % {coef['|beta|'][0]:+.3f} %/deg")
        for title, extra, names in (("plateau + breakdown", (), ()),
                                    ("plateau + breakdown + declination", (dec[ok],), ("declination",))):
            b0, coef, r2, srms, zero = hinge_fit(y[ok], ab[ok], extra, names)
            print(f"  {title}: R² = {r2:.2f}, residual RMS {srms:.1f} %")
            print(f"    plateau      {coef['const'][0]:+8.2f} ± {coef['const'][1]:.2f} %  (for |beta| < {b0:.1f} deg"
                  + (", declination 0" if names else "") + ")")
            print(f"    breakdown    {coef['slope'][0]:+8.3f} ± {coef['slope'][1]:.3f} %/deg above {b0:.1f} deg")
            if names:
                c, e = coef["declination"]
                print(f"    declination  {c:+8.3f} ± {e:.3f} %/deg  (t = {c / e:+.1f}), "
                      f"summer (+23 deg) vs. winter (-23 deg): {46 * c:+.1f} percentage points")
            print(f"    zero crossing at |beta| = {zero:.1f} deg")
        print(f"  {'class':<16}" + "".join(f"{m:>12}" for m in months) + f"{'all':>12}")
        for name_c, mask in classes(ab, ecl):
            line = f"  {name_c:<16}"
            sel_all = ok & mask
            for m in months:
                sel = sel_all & np.array([r["month"] == m for r in rows])
                line += f"{y[sel].mean():+8.1f} ({sel.sum():2d})" if sel.any() else f"{'':>12}"
            line += f"{y[sel_all].mean():+8.1f} ({sel_all.sum():2d})" if sel_all.any() else ""
            print(line)
        print(f"  {'class':<16}" + "".join(f"{s:>14}" for s, _ in seasons(dec)) + f"{'all':>14}")
        for name_c, mask in classes(ab, ecl) + [("all", np.ones(len(ab), bool))]:
            line = f"  {name_c:<16}"
            for _, smask in seasons(dec) + [("all", np.ones(len(ab), bool))]:
                sel = ok & mask & smask
                line += f"{y[sel].mean():+8.1f} ({sel.sum():3d})" if sel.any() else f"{'--':>14}"
            print(line)
        print()

    # ---- figure 1: relative change vs |beta|
    fig, axs = plt.subplots(1, len(MODELS), figsize=(14, 5.5), sharey=True)
    handles, labels = [], []
    for ax, (label, name) in zip(np.atleast_1d(axs), MODELS.items()):
        y = np.array([r[label] for r in rows])
        handles.append(ax.scatter(ab, y, s=14, color=ps.color(label), alpha=0.6, lw=0))
        labels.append(f"daily value, {name}")
        ok = np.isfinite(y)
        # binned means with standard error
        centers, means, sems = [], [], []
        for _, mask in classes(ab, ecl):
            sel = ok & mask
            if sel.sum() >= 3:
                centers.append(ab[sel].mean())
                means.append(y[sel].mean())
                sems.append(y[sel].std(ddof=1) / np.sqrt(sel.sum()))
        h_mean = ax.errorbar(centers, means, yerr=sems, fmt="s", color=ps.STATISTIC, ms=6, capsize=3, lw=1.2,
                             zorder=5)
        # plateau + breakdown fit in |beta|
        b0, coef, r2, _, zero = hinge_fit(y[ok], ab[ok])
        xs = np.linspace(0, ab.max(), 200)
        h_fit, = ax.plot(xs, coef["const"][0] + coef["slope"][0] * np.maximum(0, xs - b0), "--",
                         color=ps.STATISTIC, lw=1.2, zorder=4)
        ax.axhline(0, color=ps.ZERO, lw=0.8)
        ax.set_xlabel("|β| [deg]")
        ax.set_title(f"{name}  |  plateau {coef['const'][0]:.0f} % up to {b0:.0f}°, zero at {zero:.0f}°, "
                     f"R² = {r2:.2f}", fontsize=10)
        ax.grid(alpha=0.3)
    np.atleast_1d(axs)[0].set_ylabel(f"Δ RMS(ACC − model) vs. climatology, {args.axis} [%]")
    fig.suptitle("Daily change of the short-period accelerometer residual (high-pass < 6 h) "
                 "relative to the CERES climatology  |  negative = better", fontsize=10)
    ps.legend_below(fig, handles + [h_mean, h_fit],
                    labels + ["mean per class ± standard error", "plateau + breakdown fit"],
                    fontsize=9, top=0.95, markerscale=1.5)
    path = out_dir / f"improvement_vs_beta_{args.axis}.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"saved {path}")

    # ---- figure 2: per month over time, with |beta|
    ts_months = [m for m in args.timeseries_months if m in months]
    if not ts_months:
        print("no data for the time-series months, figure 2 skipped")
        return
    fig, axs = plt.subplots(len(ts_months), 1, figsize=(14, 3 * len(ts_months)))
    for ax, m in zip(np.atleast_1d(axs), ts_months):
        sel = [r for r in rows if r["month"] == m]
        days = np.array([np.datetime64(r["day"]) for r in sel])
        for label, name in MODELS.items():
            ax.plot(days, [r[label] for r in sel], "o-", ms=3, lw=1, color=ps.color(label), label=name)
        ax.axhline(0, color=ps.ZERO, lw=0.8)
        ax.set_ylabel("Δ RMS [%]")
        ax.grid(alpha=0.3)
        ax2 = ax.twinx()
        ax2.plot(days, [r["abs_beta"] for r in sel], color=ps.COLORS["beta"], ls="--", lw=1, label="|β|")
        ax2.set_ylabel("|β| [deg]", color=ps.COLORS["beta"])
        decl = np.mean([r["declination"] for r in sel])
        ax.set_title(f"{m}  |  Sun declination {decl:+.0f}°", fontsize=10)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ps.legend_below(fig, h1 + h2, l1 + l2, fontsize=9)
    path = out_dir / f"improvement_timeseries_{args.axis}.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"saved {path}")


if __name__ == "__main__":
    main()
