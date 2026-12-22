"""Compare simulated and observed non-gravitational accelerations of GRACE-FO, day by day and overall.

Input: one directory per day (YYYY-MM-DD) below DATA_DIR, written by the GROOPS loop.
Comparisons
-----------
erp   ERP-only simulations against each other
acc   full non-gravitational simulations against the calibrated accelerometer
      (residuals accelerometer - simulation, mean removed per day = accelerometer bias)

Output (OUT_DIR/<period>/, one folder per evaluated period):
  days/<YYYY-MM-DD>/<comparison>/   all plots and statistics of one day
  period/<comparison>/              the same for all days of the period together
  period/<comparison>_daily_*       daily statistics over time, summary over all days
  compare_erp_log.txt               console output

Excluded days (acc comparison)
------------------------------
automatic: a day is excluded if the daily RMS of the reference residual (ACC - CERES-clim) exceeds
           a factor times the median of its calendar month, per axis (default x > 2.0, z > 1.5),
           so monthly runs and the evaluation over the entire time exclude the same days:
           x catches geomagnetic storms (drag model errors), z accelerometer / eclipse events
manual:    "exclude_days" in COMPARISONS and/or --exclude on the command line
All excluded days and the reason are written to the log and to period/<comparison>_excluded_days.csv.

Usage:
  python -m evaluation.compare_erp --month 2026-05
  python -m evaluation.compare_erp --month 2026-05 --exclude 2026-05-12 2026-05-13
  python -m evaluation.compare_erp --month 2026-05 --no-auto-exclude
  python -m evaluation.compare_erp --start 2026-05-01 --end 2026-05-15
  python -m evaluation.compare_erp --all           # all day directories together (no per-day plots by default)
  python -m evaluation.compare_erp                 # period from PERIOD below
"""
import argparse
import csv
import re
import sys

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter, sosfiltfilt
from tqdm import tqdm

from common import config
from common import plot_style as ps

DATA_DIR = config.DATA_DIR             # day directories, from config.json
OUT_DIR = config.OUTPUT_DIR            # output root, from config.json

PERIOD = ("2026-05-01", "2026-05-31")   # default period if no arguments are given; None = all day directories

# name -> (file in each day directory, label)
FILES = {
    "ACC":            ("accelerometer.txt",                                 "GRACE-FO 1 accelerometer (calibrated)"),
    "CERES-clim":     ("simulate-accelerometer_CERES-albedo.txt",           "CERES SYN1deg monthly climatology (albedo + LW)"),
    "CERES-1h":       ("simulate-accelerometer_CERES-syn1deg.txt",          "CERES SYN1deg hourly (SW + LW flux)"),
    "ERA5-1h":        ("simulate-accelerometer_ERA5.txt",                   "ERA5 hourly (SW + LW flux)"),
    "CERES-clim_ERP": ("simulate-accelerometer_CERES-albedo_erp_only.txt",  "ERP only: CERES SYN1deg monthly climatology (albedo + LW)"),
    "CERES-1h_ERP":   ("simulate-accelerometer_CERES-syn1deg_erp_only.txt", "ERP only: CERES SYN1deg hourly (SW + LW flux)"),
    "ERA5-1h_ERP":    ("simulate-accelerometer_ERA5_erp_only.txt",          "ERP only: ERA5 hourly (SW + LW flux)"),
}

# series to read, differences (minuend, subtrahend), remove mean of each difference (per day)
COMPARISONS = {
    "erp": {"series": ["CERES-clim_ERP", "CERES-1h_ERP", "ERA5-1h_ERP"],
            "pairs": [("CERES-1h_ERP", "CERES-clim_ERP"),   # effect of temporal resolution (same dataset)
                      ("ERA5-1h_ERP", "CERES-clim_ERP"),    # ERA5 vs. GROOPS default
                      ("ERA5-1h_ERP", "CERES-1h_ERP")],     # effect of dataset (same resolution)
            "remove_mean": False, "highpass_hours": None, "exclude_days": []},
    # calibrated accelerometer: bias and periods > 6 h are fitted to a model (CERES climatology) during
    # calibration -> only short periods are an independent reference -> high-pass the residuals
    "acc": {"series": ["ACC", "CERES-clim", "CERES-1h", "ERA5-1h"],
            "pairs": [("ACC", "CERES-clim"), ("ACC", "CERES-1h"), ("ACC", "ERA5-1h")],
            "remove_mean": True, "highpass_hours": 6.0,
            "exclude_days": [],     # manual exclusions in addition to the automatic rule (and --exclude)
            # automatic exclusion: daily RMS of `reference` > factor x median of the period, per axis
            "auto_exclude": {"reference": "ACC − CERES-clim", "factors": {"x": 2.0, "z": 1.5}}},
}

HIGHPASS_ORDER = 4                 # Butterworth order, applied forward and backward (zero phase)
PER_DAY_PLOTS = True               # False: only daily statistics, plots only for all days together
AXES = ["x", "y", "z"]
DETAIL = (3, 8)                    # time window of the detail plots [hours since start]
SPECTRUM_ZOOM = 20                 # upper limit of the zoomed spectrum [cycles per revolution]
REVS_PER_DAY = 15.2                # fallback if the orbital frequency cannot be estimated

UNIT, UNIT_LABEL = 1e-9, "nm/s²"   # all plots in nm/s², no offset/exponent scaling
BOX = dict(boxstyle="round", facecolor="white", alpha=0.85, edgecolor="0.7")
DAY_PATTERN = re.compile(r"^\d{4}-\d{2}-\d{2}$")


# ---------------------------------------------------------------- input

def read_groops_accelerometer(path):
    """Read a GROOPS ACCELEROMETER instrument text file -> (mjd, acc[n,3])."""
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        tokens = line.split()
        if len(tokens) != 4:  # skips header line, type line and epoch count
            continue
        rows.append([float(t) for t in tokens])
    data = np.array(rows)
    return data[:, 0], data[:, 1:4]


def find_days(period):
    """Day directories (YYYY-MM-DD) below DATA_DIR within period (first, last day), sorted."""
    days = sorted(d for d in DATA_DIR.iterdir() if d.is_dir() and DAY_PATTERN.match(d.name))
    if period:
        days = [d for d in days if period[0] <= d.name <= period[1]]
    return days


def load_and_align(day_dirs, entries):
    """Read the files of all given days, concatenate them (duplicate midnight epochs removed)
    and keep only epochs common to all series (matched to 1 ms)."""
    raw = {}
    for name, (file, _) in entries.items():
        ts, accs = [], []
        for d in day_dirs:
            t, a = read_groops_accelerometer(d / file)
            ts.append(t)
            accs.append(a)
        t, a = np.concatenate(ts), np.concatenate(accs)
        key = np.round(t * 86400e3).astype(np.int64)
        key, idx = np.unique(key, return_index=True)  # sorted, duplicates removed
        raw[name] = (key, a[idx])
    common = None
    for key, _ in raw.values():
        common = key if common is None else np.intersect1d(common, key)
    if common is None or len(common) == 0:
        raise ValueError("no common epochs")
    data = {}
    for name, (key, a) in raw.items():
        data[name] = a[np.searchsorted(key, common)]
        if len(common) < len(key):
            print(f"  {name}: {len(key)} epochs, {len(key) - len(common)} not common to all files")
    return common / 86400e3, data


def available_days(days, entries):
    """Days on which all files of a comparison exist."""
    ok, missing = [], []
    for d in days:
        (ok if all((d / file).exists() for file, _ in entries.values()) else missing).append(d)
    return ok, missing


# ---------------------------------------------------------------- statistics

rms = lambda v: np.sqrt(np.nanmean(v**2))


def pair_stats(a, b, diff):
    """Statistics of diff = a - b; rel. difference is relative to RMS of b."""
    out = []
    for k in range(3):
        s = {"rms_a": rms(a[:, k]), "rms_b": rms(b[:, k]), "mean_diff": np.nanmean(diff[:, k]),
             "rms_diff": rms(diff[:, k]), "max_diff": np.nanmax(np.abs(diff[:, k]))}
        s["rel"] = s["rms_diff"] / s["rms_b"]
        out.append(s)
    return out


# ---------------------------------------------------------------- plot helpers

def time_axis(t):
    """Hour of the day for arcs up to one day, day of the month for periods within one calendar month,
    days since the first day for longer periods.
    Returns (x, label, factor hours -> axis unit, x of the first epoch)."""
    if t[-1] - t[0] <= 1:
        return (t - t[0]) * 24, "hour / day", 1.0, 0.0
    epoch = np.datetime64("1858-11-17")                                    # MJD 0
    first, last = epoch + int(np.floor(t[0] + 1e-9)), epoch + int(np.floor(t[-1] - 1e-9))
    if str(first)[:7] == str(last)[:7]:
        x = t - np.floor(t[0] + 1e-9) + int(str(first)[8:10])            # day 1 starts at 1.0
        return x, "day / month", 1 / 24, x[0]
    return t - t[0], f"days since {first}", 1 / 24, 0.0


def finish(fig, axs, path, title, bottom, xlim=None, hour_lines=False):
    """Grid, optional time window, layout above the legend (bottom margin from ps.legend_below), save."""
    for a in np.atleast_1d(axs).flat:
        a.grid(alpha=0.3)
        a.ticklabel_format(axis="y", style="plain", useOffset=False)
        if xlim is not None:
            a.set_xlim(*xlim)
            if hour_lines:
                for h in range(int(np.floor(xlim[0])), int(np.ceil(xlim[1])) + 1):
                    a.axvline(h, color=ps.REFERENCE, lw=0.4, ls=":")
    fig.suptitle(title, fontsize=10)
    fig.tight_layout(rect=(0, bottom, 1, 0.97))
    fig.savefig(path, dpi=150)
    print(f"  saved {path.name}")


def plot_overview(t, data, labels, path, title, detail=None):
    x, xlabel, h2x, x0 = time_axis(t)
    fig, axs = plt.subplots(3, 1, figsize=(14, 9), sharex=True)
    for k, ax in enumerate(AXES):
        for name, a in data.items():
            axs[k].plot(x, a[:, k] / UNIT, lw=0.8, color=ps.color(name), label=labels[name])
        axs[k].set_ylabel(f"{ax} [{UNIT_LABEL}]")
    axs[-1].set_xlabel(xlabel)
    bottom = ps.legend_below(fig, *axs[0].get_legend_handles_labels(), fontsize=8, top=0.97)
    finish(fig, axs, path, title, bottom)
    if detail:
        finish(fig, axs, path.with_stem(path.stem + "_detail"), title, bottom,
               xlim=(x0 + detail[0] * h2x, x0 + detail[1] * h2x), hour_lines=h2x == 1.0)
    plt.close(fig)


def plot_pair(t, a, b, label_a, label_b, diff, stats, path, title, colors, detail=None):
    """colors: (series a, series b, difference)."""
    x, xlabel, h2x, x0 = time_axis(t)
    fig, axs = plt.subplots(3, 2, figsize=(14, 9.5), sharex=True)
    for k, ax in enumerate(AXES):
        st = stats[k]
        axs[k, 0].plot(x, b[:, k] / UNIT, lw=0.8, color=colors[1], label=label_b)
        axs[k, 0].plot(x, a[:, k] / UNIT, lw=0.8, color=colors[0], label=label_a)
        axs[k, 0].set_ylabel(f"{ax} [{UNIT_LABEL}]")
        axs[k, 0].text(0.01, 0.03, f"RMS {st['rms_b'] / UNIT:8.4f}  ({label_b})\nRMS {st['rms_a'] / UNIT:8.4f}  ({label_a})",
                       transform=axs[k, 0].transAxes, fontsize=7, family="monospace", va="bottom", bbox=BOX)
        axs[k, 1].plot(x, diff[:, k] / UNIT, lw=0.8, color=colors[2], label=f"{label_a} − {label_b}")
        axs[k, 1].set_ylabel(f"Δ{ax} [{UNIT_LABEL}]")
        axs[k, 1].text(0.01, 0.03,
                       f"mean {st['mean_diff'] / UNIT:8.4f}\nRMS  {st['rms_diff'] / UNIT:8.4f}\n"
                       f"max  {st['max_diff'] / UNIT:8.4f}\nrel. {st['rel']:8.1%}",
                       transform=axs[k, 1].transAxes, fontsize=7, family="monospace", va="bottom", bbox=BOX)
    axs[0, 0].set_title("Accelerations (SRF)")
    axs[0, 1].set_title("Difference")
    axs[2, 0].set_xlabel(xlabel)
    axs[2, 1].set_xlabel(xlabel)
    handles, labels = axs[0, 0].get_legend_handles_labels()
    h_d, l_d = axs[0, 1].get_legend_handles_labels()
    bottom = ps.legend_below(fig, handles + h_d, labels + l_d, ncol=2, fontsize=8, top=0.97)
    finish(fig, axs, path, title, bottom)
    if detail:
        finish(fig, axs, path.with_stem(path.stem + "_detail"), title, bottom,
               xlim=(x0 + detail[0] * h2x, x0 + detail[1] * h2x), hour_lines=h2x == 1.0)
    plt.close(fig)


def estimate_revolutions_per_day(t, data):
    """Orbital frequency from the strongest peak between 12 and 18 cycles per day of the
    radial (z) component, averaged over all series; falls back to REVS_PER_DAY."""
    dt = np.median(np.diff(t))
    peaks = []
    for a in data.values():
        v = np.nan_to_num(a[:, 2] - np.nanmean(a[:, 2]))
        if not np.any(v):
            continue
        n = 8 * len(v)  # zero padding for a finer frequency grid
        amp = np.abs(np.fft.rfft(v * np.hanning(len(v)), n))
        f = np.fft.rfftfreq(n, dt)
        band = (f > 12) & (f < 18)
        if np.any(band):
            peaks.append(f[band][np.argmax(amp[band])])
    if not peaks:
        return REVS_PER_DAY
    return float(np.median(peaks))


def amplitude_spectrum(v, dt):
    """One-sided amplitude spectrum with Hann window (amplitude-corrected) -> (f [cpd], amp)."""
    v = np.nan_to_num(v - np.nanmean(v))
    w = np.hanning(len(v))
    amp = 2 / np.sum(w) * np.abs(np.fft.rfft(v * w))
    f = np.fft.rfftfreq(len(v), dt)
    return f[1:], np.where(amp[1:] > 0, amp[1:], np.nan)  # zero amplitude is not plottable on log scale


def plot_spectra(t, diffs, revs_per_day, path, title):
    """Amplitude spectra of all differences per axis, in cycles per revolution:
    full range (log-log) and a zoom (linear) with orbit and hourly harmonics marked."""
    dt = np.median(np.diff(t))  # days
    if np.max(np.abs(np.diff(t) - dt)) > 1e-6:
        print("  warning: non-uniform sampling, spectra are approximate")
    hourly = 24 / revs_per_day  # hourly steps (24 cpd) in cycles per revolution
    xlabel = f"frequency [cycles per revolution]  (1 rev = {24 / revs_per_day * 60:.1f} min, {revs_per_day:.2f} rev/day)"

    spectra = {label: [amplitude_spectrum(d[:, k], dt) for k in range(3)] for label, d in diffs.items()}

    for suffix, zoom in (("", None), ("_zoom", SPECTRUM_ZOOM)):
        fig, axs = plt.subplots(3, 1, figsize=(14, 9), sharex=True)
        for k, ax in enumerate(AXES):
            for label, spec in spectra.items():
                f, amp = spec[k]
                axs[k].plot(f / revs_per_day, amp / UNIT, lw=0.7, color=ps.color(label), label=label)
            axs[k].set_yscale("log")
            axs[k].set_ylabel(f"amplitude Δ{ax} [{UNIT_LABEL}]")
            axs[k].grid(alpha=0.3, which="both")
            if zoom is None:
                axs[k].set_xscale("log")
            else:
                axs[k].set_xlim(0, zoom)
                for n in range(1, int(zoom) + 1):  # orbit harmonics
                    axs[k].axvline(n, color=ps.REFERENCE, lw=0.5, ls=":")
                for m in range(1, int(zoom / hourly) + 1):  # harmonics of the hourly steps
                    axs[k].axvline(m * hourly, color=ps.REFERENCE, lw=0.6, ls="--")
            sec = axs[k].secondary_xaxis("top", functions=(lambda x: x * revs_per_day, lambda x: x / revs_per_day))
            if k == 0:
                sec.set_xlabel("cycles per day")
            else:
                sec.set_xticklabels([])
        handles, labels = axs[0].get_legend_handles_labels()
        if zoom is not None:
            handles += [plt.Line2D([], [], color=ps.REFERENCE, lw=0.5, ls=":"),
                        plt.Line2D([], [], color=ps.REFERENCE, lw=0.6, ls="--")]
            labels += ["orbit harmonics (n per rev)", "hourly harmonics (n × 24 per day)"]
        axs[-1].set_xlabel(xlabel)
        fig.suptitle(title + ("  (zoom)" if zoom else "") + "  |  Hann window", fontsize=10)
        ps.legend_below(fig, handles, labels, fontsize=8, top=0.97)
        out = path.with_stem(path.stem + suffix)
        fig.savefig(out, dpi=150)
        plt.close(fig)
        print(f"  saved {out.name}")


def plot_rms_summary(all_stats, path, title):
    """Bar chart: RMS of every difference, one panel per axis with its own scale."""
    labels = list(all_stats)
    fig, axs = plt.subplots(1, 3, figsize=(14, 5))
    for k, ax in enumerate(AXES):
        vals = [all_stats[label][k]["rms_diff"] / UNIT for label in labels]
        bars = axs[k].bar(range(len(labels)), vals, color=[ps.color(label) for label in labels])
        axs[k].bar_label(bars, fmt="%.4f", fontsize=8)
        axs[k].set_xticks(range(len(labels)), labels, rotation=15, ha="right", fontsize=8)
        axs[k].set_title(f"{ax}", fontsize=10)
        axs[k].set_ylabel(f"RMS of difference [{UNIT_LABEL}]")
        axs[k].grid(alpha=0.3, axis="y")
        axs[k].ticklabel_format(axis="y", style="plain", useOffset=False)
        lo, hi = min(vals), max(vals)
        pad = max(hi - lo, 0.02 * hi)
        axs[k].set_ylim(max(0, lo - 2 * pad), hi + pad)  # zoom onto the bars so small differences are visible
    fig.suptitle(title + "  |  y-axes zoomed per panel", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"  saved {path.name}")


def plot_daily(rows, comparison, out_dir, title):
    """Daily RMS and mean of every difference, per axis, over the days."""
    labels = list(dict.fromkeys(r["difference"] for r in rows))
    days = sorted({r["day"] for r in rows})
    x = np.arange(len(days))
    for key, ylabel, fname in (("rms_diff", "daily RMS", "rms"), ("mean_diff", "daily mean", "mean")):
        fig, axs = plt.subplots(3, 1, figsize=(14, 9), sharex=True)
        for k, ax in enumerate(AXES):
            for label in labels:
                vals = [next((r[key] for r in rows if r["day"] == d and r["difference"] == label and r["axis"] == ax), np.nan)
                        for d in days]
                axs[k].plot(x, np.array(vals) / UNIT, "o-", ms=4 if len(days) <= 40 else 2, lw=1,
                            color=ps.color(label), label=label)
            axs[k].set_ylabel(f"{ylabel} Δ{ax} [{UNIT_LABEL}]")
            axs[k].grid(alpha=0.3)
            axs[k].ticklabel_format(axis="y", style="plain", useOffset=False)
            if key == "mean_diff":
                axs[k].axhline(0, color=ps.ZERO, lw=0.6)
        step = max(1, len(days) // 40)            # at most ~40 labels
        axs[-1].set_xticks(x[::step], days[::step], rotation=30, ha="right")
        if len(days) > 40:
            for a in axs:
                for xm in [i for i, d in enumerate(days) if d.endswith("-01")]:   # month boundaries
                    a.axvline(xm, color=ps.REFERENCE, lw=0.6, ls="--")
        fig.suptitle(f"{title}: {ylabel} per day", fontsize=10)
        ps.legend_below(fig, *axs[0].get_legend_handles_labels(), fontsize=8, top=0.97)
        path = out_dir / f"{comparison}_daily_{fname}.png"
        fig.savefig(path, dpi=150)
        plt.close(fig)
        print(f"  saved {path.name}")


def summarize_daily(rows, comparison, out_dir):
    """Statistics of the daily values over all days; for residuals against a common reference also the ranking."""
    labels = list(dict.fromkeys(r["difference"] for r in rows))
    days = sorted({r["day"] for r in rows})
    summary = []
    print(f"\n{comparison}: daily statistics over {len(days)} days   [{UNIT_LABEL}]")
    print(f"{'difference':<32} {'axis':>4} {'mean RMS':>10} {'std RMS':>9} {'min RMS':>9} {'max RMS':>9} {'mean of means':>14}")
    for label in labels:
        for ax in AXES:
            sel = [r for r in rows if r["difference"] == label and r["axis"] == ax]
            rms_d = np.array([r["rms_diff"] for r in sel]) / UNIT
            mean_d = np.array([r["mean_diff"] for r in sel]) / UNIT
            s = {"difference": label, "axis": ax, "days": len(sel), "mean_rms": rms_d.mean(),
                 "std_rms": rms_d.std(ddof=1) if len(sel) > 1 else 0.0,
                 "min_rms": rms_d.min(), "max_rms": rms_d.max(), "mean_of_means": mean_d.mean()}
            summary.append(s)
            print(f"{label:<32} {ax:>4} {s['mean_rms']:10.4f} {s['std_rms']:9.4f} {s['min_rms']:9.4f} "
                  f"{s['max_rms']:9.4f} {s['mean_of_means']:14.4f}")

    # ranking: smallest daily RMS (only meaningful for differences against a common reference, e.g. ACC)
    references = {label.split(" − ")[0] for label in labels}
    if len(references) == 1 and len(labels) > 1:
        print(f"\n{comparison}: number of days with the smallest RMS (best model per day)")
        for ax in AXES:
            wins = {label: 0 for label in labels}
            for d in days:
                vals = {r["difference"]: r["rms_diff"] for r in rows if r["day"] == d and r["axis"] == ax}
                wins[min(vals, key=vals.get)] += 1
            print(f"  {ax}: " + ", ".join(f"{label} {n}/{len(days)}" for label, n in wins.items()))

    with open(out_dir / f"{comparison}_daily_summary.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    with open(out_dir / f"{comparison}_daily_stats.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"  saved {comparison}_daily_summary.csv ({UNIT_LABEL}), {comparison}_daily_stats.csv (m/s²)")


# ---------------------------------------------------------------- filter

def highpass(t, x, hours):
    """Zero-phase Butterworth high-pass (periods shorter than `hours` pass), applied to each
    contiguous segment separately (gaps > 1.5 sampling intervals split the series)."""
    dt = np.median(np.diff(t)) * 86400  # [s]
    sos = butter(HIGHPASS_ORDER, 1 / (hours * 3600), btype="highpass", fs=1 / dt, output="sos")
    out = np.full_like(x, np.nan)
    breaks = np.where(np.diff(t) * 86400 > 1.5 * dt)[0] + 1
    for seg in np.split(np.arange(len(t)), breaks):
        if len(seg) * dt < 2 * hours * 3600:   # too short to filter reliably
            continue
        xs = x[seg]
        padlen = min(len(seg) - 1, int(hours * 3600 / dt))  # mirror one cut-off period at the ends
        out[seg] = sosfiltfilt(sos, xs - np.nanmean(xs, axis=0), axis=0, padlen=padlen)
    return out


# ---------------------------------------------------------------- main

def run_comparison(name, cfg, t, data, out_dir, header, plots=True, detail=DETAIL, keep=None):
    """Statistics (and plots) of one comparison; returns one row of statistics per difference and axis.
    Filtering uses the full series; statistics and plots only the epochs in `keep` (default: all).
    This way a day can be filtered together with its neighbours, avoiding filter edge effects."""
    if keep is None:
        keep = np.ones(len(t), dtype=bool)
    t_full, data_full = t, data
    t, data = t_full[keep], {n: v[keep] for n, v in data_full.items()}
    labels = {n: FILES[n][1] for n in cfg["series"]}
    remove_mean = cfg["remove_mean"]
    hp = cfg.get("highpass_hours")
    note = f"high-pass < {hp:g} h" if hp else ("mean removed per day" if remove_mean else "")
    if plots:
        out_dir.mkdir(parents=True, exist_ok=True)
        plot_overview(t, data, labels, out_dir / f"{name}_overview.png", f"{name}: all series  |  {header}", detail)

    segments = np.floor(t_full + 1e-9)  # day of each epoch, the mean is removed per day
    all_stats, diffs, rows = {}, {}, []
    if note:
        print(f"  RMS / max of differences: {note}")
    print(f"{'difference':<32} {'axis':>4} {'mean':>10} {'RMS':>10} {'max |d|':>10} {'rel.':>8}   [{UNIT_LABEL}]")
    for a_name, b_name in cfg["pairs"]:
        a, b = data[a_name], data[b_name]
        diff = data_full[a_name] - data_full[b_name]
        stats = pair_stats(a, b, diff[keep])
        if hp:
            diff = highpass(t_full, diff, hp)
        elif remove_mean:
            for seg in np.unique(segments):
                m = segments == seg
                diff[m] -= np.nanmean(diff[m], axis=0)
        diff = diff[keep]
        if hp or remove_mean:
            for k in range(3):
                stats[k]["rms_diff"] = rms(diff[:, k])
                stats[k]["max_diff"] = np.nanmax(np.abs(diff[:, k]))
                stats[k]["rel"] = stats[k]["rms_diff"] / stats[k]["rms_b"]
        label = f"{a_name} − {b_name}"
        all_stats[label], diffs[label] = stats, diff
        for k, ax in enumerate(AXES):
            s = stats[k]
            print(f"{label:<32} {ax:>4} {s['mean_diff'] / UNIT:10.4f} {s['rms_diff'] / UNIT:10.4f} "
                  f"{s['max_diff'] / UNIT:10.4f} {s['rel']:8.1%}")
            rows.append({"difference": label, "axis": ax, **{key: s[key] for key in s}})
        if plots:
            norm_line = (f"|{b_name}| RMS {rms(np.linalg.norm(b, axis=1)) / UNIT:.4f} {UNIT_LABEL}, "
                         f"|diff| RMS {rms(np.linalg.norm(diff, axis=1)) / UNIT:.4f} {UNIT_LABEL}")
            plot_pair(t, a, b, labels[a_name], labels[b_name], diff, stats,
                      out_dir / f"{name}_{a_name}_minus_{b_name}.png",
                      f"{header}   |   {norm_line}" + (f"   |   {note}" if note else ""),
                      (ps.color(a_name), ps.color(b_name), ps.color(label)), detail)

    if plots:
        if len(diffs) > 1:
            plot_overview(t, diffs, {lab: lab for lab in diffs}, out_dir / f"{name}_differences.png",
                          f"{name}: differences" + (f" ({note})" if note else "") + f"  |  {header}",
                          detail)
        revs_per_day = estimate_revolutions_per_day(t, data)
        print(f"  orbital frequency {revs_per_day:.3f} rev/day")
        plot_spectra(t, diffs, revs_per_day, out_dir / f"{name}_spectra.png",
                     f"{name}: amplitude spectra of differences" + (f" ({note})" if note else ""))
        plot_rms_summary(all_stats, out_dir / f"{name}_rms_summary.png",
                         f"{name}: RMS of differences" + (f" ({note})" if note else "") + f"  |  {header}")
        with open(out_dir / f"{name}_stats.csv", "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(f"  saved {name}_stats.csv (values in m/s²)")
    return rows


class Tee:
    """Write to the console and a log file at the same time."""
    def __init__(self, path):
        self.file = open(path, "w", encoding="utf-8")
        self.console = sys.stdout

    def write(self, text):
        with tqdm.external_write_mode(file=sys.stderr):  # keep the progress bar intact
            self.console.write(text)
        self.file.write(text)
        self.file.flush()

    def flush(self):
        self.console.flush()
        self.file.flush()


def auto_outliers(daily_rows, rule):
    """Days whose daily RMS of rule['reference'] exceeds factor x median (per axis).
    Returns {day: reason} and the medians used."""
    flagged, medians = {}, {}
    for ax, factor in rule["factors"].items():
        vals = {r["day"]: r["rms_diff"] for r in daily_rows if r["difference"] == rule["reference"] and r["axis"] == ax}
        for month in sorted({day[:7] for day in vals}):       # median per calendar month
            month_vals = {d: v for d, v in vals.items() if d.startswith(month)}
            med = float(np.median(list(month_vals.values())))
            medians[(month, ax)] = med
            for day, v in month_vals.items():
                if v > factor * med:
                    reason = f"{ax}: {v / UNIT:.2f} {UNIT_LABEL} = {v / med:.2f} x median {month} (> {factor:g})"
                    flagged[day] = f"{flagged[day]}; {reason}" if day in flagged else reason
    return dict(sorted(flagged.items())), medians


def write_excluded(path, excluded):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["day", "rule", "reason"])
        for day, (rule, reason) in sorted(excluded.items()):
            writer.writerow([day, rule, reason])


def run_all(period, out_root, extra_exclude=(), auto_exclude=True, day_plots=PER_DAY_PLOTS):
    """day_plots: True / False for all days, or a set of days (YYYY-MM-DD) to plot."""
    days = find_days(period)
    if not days:
        print(f"no day directories (YYYY-MM-DD) found in {DATA_DIR}")
        return
    print(f"{len(days)} day directories: {days[0].name} ... {days[-1].name}\n")

    for name, cfg in COMPARISONS.items():
        entries = {n: FILES[n] for n in cfg["series"]}
        rule = cfg.get("auto_exclude") if auto_exclude else None
        manual = set(cfg.get("exclude_days", []))
        if rule:  # command-line exclusions apply to comparisons with an automatic rule (accelerometer)
            manual |= set(extra_exclude)
        excluded_log = {}   # day -> (rule, reason)
        excluded = [d for d in days if d.name in manual]
        for d in excluded:
            excluded_log[d.name] = ("manual", "exclude_days / --exclude")
        if excluded:
            print(f"{name}: manually excluded {', '.join(d.name for d in excluded)}")
        if rule:
            print(f"{name}: automatic exclusion: daily RMS({rule['reference']}) > "
                  + ", ".join(f"{f:g} x median in {ax}" for ax, f in rule["factors"].items()))
        ok, missing = available_days([d for d in days if d not in excluded], entries)
        if missing:
            print(f"{name}: skipping days with missing files: {', '.join(d.name for d in missing)}")
        if not ok:
            print(f"{name}: no complete day, skipped\n")
            continue

        # day by day
        daily_rows = []
        for i, d in enumerate(tqdm(ok, desc=f"{name}", unit="day", file=sys.stderr, leave=True)):
            print(f"===== {name}  {d.name} =====")
            mjd = (np.datetime64(d.name) - np.datetime64("1858-11-17")).astype(int)
            window = [d]
            if cfg.get("highpass_hours"):  # filter together with directly adjacent days
                window = [x for x in ok[max(0, i - 1):i + 2]
                          if abs((np.datetime64(x.name) - np.datetime64(d.name)).astype(int)) <= 1]
            t, data = load_and_align(window, entries)
            keep = (t >= mjd - 1e-9) & (t <= mjd + 1 + 1e-9)
            header = f"{d.name}  |  {int(keep.sum())} epochs"
            rows = run_comparison(name, cfg, t, data, out_root / "days" / d.name / name, header,
                                  plots=d.name in day_plots if isinstance(day_plots, set) else day_plots,
                                  keep=keep)
            daily_rows += [{"day": d.name, **r} for r in rows]
            print()

        # automatic exclusion, based on the daily statistics of the whole period
        if rule:
            flagged, medians = auto_outliers(daily_rows, rule)
            print(f"{name}: monthly medians of the daily RMS({rule['reference']}) [{UNIT_LABEL}]:")
            for month in sorted({m for m, _ in medians}):
                print(f"  {month}  " + ", ".join(f"{ax} {medians[(month, ax)] / UNIT:.3f}"
                                                 for (m, ax) in medians if m == month))
            if flagged:
                print(f"{name}: automatically excluded {len(flagged)} day(s):")
                for day, reason in flagged.items():
                    print(f"  {day}  {reason}")
                    excluded_log[day] = ("automatic", reason)
                daily_rows = [r for r in daily_rows if r["day"] not in flagged]
                ok = [d for d in ok if d.name not in flagged]
            else:
                print(f"{name}: no day excluded automatically")
            print()
        if not ok:
            print(f"{name}: no day left after exclusion\n")
            continue

        # all days together
        print(f"===== {name}  all days ({ok[0].name} ... {ok[-1].name}) =====")
        t, data = load_and_align(ok, entries)
        header = f"{ok[0].name} ... {ok[-1].name}  |  {len(ok)} days, {len(t)} epochs"
        out_all = out_root / "period"
        run_comparison(name, cfg, t, data, out_all / name, header, plots=True)
        plot_daily(daily_rows, name, out_all, name)
        summarize_daily(daily_rows, name, out_all)
        if excluded_log:
            write_excluded(out_all / f"{name}_excluded_days.csv", excluded_log)
            print(f"  saved {name}_excluded_days.csv ({len(excluded_log)} days)")
        print()


def parse_period():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--month", help="evaluate one month, YYYY-MM")
    parser.add_argument("--start", help="first day, YYYY-MM-DD")
    parser.add_argument("--end", help="last day, YYYY-MM-DD")
    parser.add_argument("--all", action="store_true", help="evaluate all day directories together")
    parser.add_argument("--day-plots", dest="day_plots", action="store_true", default=None,
                        help="write plots for every day (default: on for months/periods, off for --all)")
    parser.add_argument("--no-day-plots", dest="day_plots", action="store_false")
    parser.add_argument("--plot-days", nargs="+", metavar="YYYY-MM-DD",
                        help="plots only for these days (days outside the period are ignored)")
    parser.add_argument("--exclude", nargs="+", default=[], metavar="YYYY-MM-DD",
                        help="days to exclude from the accelerometer comparison, in addition to the rules")
    parser.add_argument("--no-auto-exclude", action="store_true", help="disable the automatic exclusion rule")
    args = parser.parse_args()
    opts = {"extra_exclude": args.exclude, "auto_exclude": not args.no_auto_exclude,
            "day_plots": PER_DAY_PLOTS if args.day_plots is None else args.day_plots}
    if args.plot_days:
        if args.day_plots is not None:
            parser.error("--plot-days cannot be combined with --day-plots/--no-day-plots")
        opts["day_plots"] = set(args.plot_days)
    if args.all:
        if args.month or args.start or args.end:
            parser.error("--all cannot be combined with --month/--start/--end")
        if args.day_plots is None and not args.plot_days:
            opts["day_plots"] = False
        return None, "all", opts
    if args.month:
        first = np.datetime64(args.month + "-01")
        last = (first.astype("datetime64[M]") + 1).astype("datetime64[D]") - 1
        return (str(first), str(last)), args.month, opts
    if args.start or args.end:
        if not (args.start and args.end):
            parser.error("--start and --end must be given together")
        return (args.start, args.end), f"{args.start}_{args.end}", opts
    if PERIOD:
        return PERIOD, f"{PERIOD[0]}_{PERIOD[1]}", opts
    return None, "all", opts


def main():
    period, label, opts = parse_period()
    out_root = OUT_DIR / label
    out_root.mkdir(parents=True, exist_ok=True)
    log_path = out_root / "compare_erp_log.txt"
    tee = Tee(log_path)
    sys.stdout = tee
    try:
        print(f"period {period[0]} ... {period[1]}" if period else "period: all day directories")
        print(f"output {out_root}\n")
        if opts["extra_exclude"]:
            print(f"command line: excluding {', '.join(opts['extra_exclude'])} (accelerometer comparison)")
        if not opts["auto_exclude"]:
            print("command line: automatic exclusion disabled")
        run_all(period, out_root, **opts)
    finally:
        sys.stdout = tee.console
        tee.file.close()
    print(f"log saved to {log_path}")


if __name__ == "__main__":
    main()
