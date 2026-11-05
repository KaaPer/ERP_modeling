"""Improvement of hourly ERP inputs over the CERES climatology as a function of the beta angle.

Reads the daily accelerometer residual statistics written by compare_erp.py
(Plots/<month>/period/acc_daily_stats.csv) and the beta angle from beta_angle.py, and plots
the daily relative change of the residual RMS (high-pass, z) against |beta|, coloured by month.

Relative change = (RMS(ACC - model) - RMS(ACC - CERES-clim)) / RMS(ACC - CERES-clim)
negative = model fits the accelerometer better than the climatology.

Usage:
    python plot_beta_improvement.py
    python plot_beta_improvement.py --months 2025-12 2026-01 2026-05 2026-07 --axis z
"""
import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

PLOT_DIR = Path.home() / "Masterarbeit/Masterarbeit/Plots"
BETA_FILE = PLOT_DIR / "beta_angle_2025-09-01_2026-08-31.csv"
MONTHS = ["2025-09", "2025-10", "2025-11", "2025-12", "2026-01", "2026-02",
          "2026-03", "2026-04", "2026-05", "2026-06", "2026-07", "2026-08"]
EXCLUDE_DAYS = []   # exclusions are handled in compare_erp.py

REFERENCE = "ACC − CERES-clim"
MODELS = {"ACC − CERES-1h": "CERES SYN1deg hourly", "ACC − ERA5-1h": "ERA5 hourly"}
BINS = [0, 20, 40, 55, 62, 66, 90]            # |beta| bins for the summary [deg]


def load_beta(path):
    rows = list(csv.DictReader(open(path)))
    t = np.array([np.datetime64(r["date"]).astype(int) for r in rows])
    b = np.array([float(r["beta_deg"]) for r in rows])
    d = np.array([float(r["sun_declination_deg"]) for r in rows])
    return lambda day: (np.interp(np.datetime64(day).astype(int), t, b),
                        np.interp(np.datetime64(day).astype(int), t, d))


def load_month(month, axis):
    """day -> {difference label: daily RMS} for one month and axis."""
    path = PLOT_DIR / month / "period" / "acc_daily_stats.csv"
    if not path.exists():
        print(f"  {month}: {path} not found, skipped")
        return {}
    out = {}
    for r in csv.DictReader(open(path)):
        if r["axis"] == axis and r["day"] not in EXCLUDE_DAYS:
            out.setdefault(r["day"], {})[r["difference"]] = float(r["rms_diff"])
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--months", nargs="+", default=MONTHS)
    parser.add_argument("--axis", default="z", choices=["x", "y", "z"])
    args = parser.parse_args()

    beta_at = load_beta(BETA_FILE)
    rows = []
    for month in args.months:
        for day, vals in sorted(load_month(month, args.axis).items()):
            if REFERENCE not in vals:
                continue
            beta, decl = beta_at(day)
            row = {"month": month, "day": day, "beta": beta, "abs_beta": abs(beta), "declination": decl,
                   "rms_clim": vals[REFERENCE]}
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
    cmap = plt.get_cmap("twilight")        # cyclic: neighbouring months get similar colors, Dec and Jan connect
    colors = {m: cmap((int(m[5:7]) - 1) / 12) for m in months}
    ab = np.array([r["abs_beta"] for r in rows])

    # ---- summary
    print(f"axis {args.axis}, {len(rows)} days, months {', '.join(months)}")
    print(f"relative change of the residual RMS vs. CERES climatology [%] (negative = better)\n")
    for label, name in MODELS.items():
        y = np.array([r[label] for r in rows])
        ok = np.isfinite(y)
        r_corr = np.corrcoef(ab[ok], y[ok])[0, 1]
        slope, icpt = np.polyfit(ab[ok], y[ok], 1)
        print(f"{name}: r(|beta|) = {r_corr:.2f}, fit {icpt:+.1f} % {slope:+.2f} %/deg "
              f"(zero crossing at |beta| = {-icpt / slope:.0f} deg)")
        print(f"  {'|beta| bin':<12}" + "".join(f"{m:>12}" for m in months) + f"{'all':>12}")
        for lo, hi in zip(BINS[:-1], BINS[1:]):
            line = f"  {f'{lo}-{hi}':<12}"
            sel_all = ok & (ab >= lo) & (ab < hi)
            for m in months:
                sel = sel_all & np.array([r["month"] == m for r in rows])
                line += f"{y[sel].mean():+8.1f} ({sel.sum():2d})" if sel.any() else f"{'':>12}"
            line += f"{y[sel_all].mean():+8.1f} ({sel_all.sum():2d})" if sel_all.any() else ""
            print(line)
        print()

    # ---- figure 1: relative change vs |beta|
    fig, axs = plt.subplots(1, len(MODELS), figsize=(14, 5.5), sharey=True)
    for ax, (label, name) in zip(np.atleast_1d(axs), MODELS.items()):
        y = np.array([r[label] for r in rows])
        for m in months:
            sel = np.array([r["month"] == m for r in rows])
            ax.scatter(ab[sel], y[sel], s=22, color=colors[m], label=m, alpha=0.85)
        ok = np.isfinite(y)
        slope, icpt = np.polyfit(ab[ok], y[ok], 1)
        xs = np.linspace(ab.min(), ab.max(), 50)
        ax.plot(xs, icpt + slope * xs, "k--", lw=1,
                label=f"linear fit, r = {np.corrcoef(ab[ok], y[ok])[0, 1]:.2f}")
        ax.axhline(0, color="0.3", lw=0.8)
        ax.set_xlabel("|β| [deg]")
        ax.set_title(name, fontsize=10)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    np.atleast_1d(axs)[0].set_ylabel(f"Δ RMS(ACC − model) vs. climatology, {args.axis} [%]")
    fig.suptitle("Daily change of the short-period accelerometer residual (high-pass < 6 h) "
                 "relative to the CERES climatology  |  negative = better", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    path = out_dir / f"improvement_vs_beta_{args.axis}.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"saved {path}")

    # ---- figure 2: per month over time, with |beta|
    fig, axs = plt.subplots(len(months), 1, figsize=(14, 3 * len(months)))
    for ax, m in zip(np.atleast_1d(axs), months):
        sel = [r for r in rows if r["month"] == m]
        days = np.array([np.datetime64(r["day"]) for r in sel])
        for label, name in MODELS.items():
            ax.plot(days, [r[label] for r in sel], "o-", ms=3, lw=1, label=name)
        ax.axhline(0, color="0.3", lw=0.8)
        ax.set_ylabel("Δ RMS [%]")
        ax.grid(alpha=0.3)
        ax2 = ax.twinx()
        ax2.plot(days, [r["abs_beta"] for r in sel], color="0.5", ls="--", lw=1, label="|β|")
        ax2.set_ylabel("|β| [deg]", color="0.4")
        decl = np.mean([r["declination"] for r in sel])
        ax.set_title(f"{m}  |  Sun declination {decl:+.0f}°", fontsize=10)
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, fontsize=8, loc="upper right")
    fig.tight_layout()
    path = out_dir / f"improvement_timeseries_{args.axis}.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"saved {path}")


if __name__ == "__main__":
    main()
