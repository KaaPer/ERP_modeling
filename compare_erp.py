"""Compare simulated and observed non-gravitational accelerations of GRACE-FO.

Comparisons
-----------
erp   ERP-only simulations against each other (ERA5 - CERES)
      (radiationPressure with factorSolarRadiation = factorThermalRadiation = 0)
acc   full non-gravitational simulations against the calibrated accelerometer
      (residuals accelerometer - simulation, accelerometer is the reference)

All comparisons are run on every call; one is skipped if one of its files is missing.
Usage:  python compare_erp.py
"""
import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

if sys.platform.startswith("win"):
    BASE_DIR = Path(r"C:\Uni\Masterarbeit")
else:
    BASE_DIR = Path.home() / "Masterarbeit/Masterarbeit"
DATA_DIR = BASE_DIR / "Data"
OUT_DIR = BASE_DIR / "Plots"

# name -> (file, label)
FILES = {
    "ACC":       ("accelerometer.txt",                                "GRACE-FO 1 accelerometer (calibrated)"),
    "CERES":     ("simulate-accelerometer_CERES-albedo.txt",          "full model, ERP: CERES albedo + LW climatology"),
    "SYN1DEG":     ("simulate-accelerometer_CERES-syn1deg.txt",          "full model, ERP: CERES SYN1deg SW + LW hourly"),
    "ERA5":      ("simulate-accelerometer_ERA5.txt",                  "full model, ERP: ERA5 SW + LW hourly"),
    "CERES_ERP": ("simulate-accelerometer_CERES-albedo_erp_only.txt", "ERP only: CERES albedo + LW climatology"),
    "SYN1DEG_ERP": ("simulate-accelerometer_CERES-syn1deg_erp_only.txt", "ERP only: CERES SYN1deg SW + LW hourly"),
    "ERA5_ERP":  ("simulate-accelerometer_ERA5_erp_only.txt",         "ERP only: ERA5 SW + LW hourly"),
}

# series to read, differences (minuend, subtrahend), remove mean of each difference
COMPARISONS = {
    "erp": {"series": ["CERES_ERP", "ERA5_ERP", "SYN1DEG_ERP"],
            "pairs": [("ERA5_ERP", "CERES_ERP"), ("SYN1DEG_ERP", "CERES_ERP"), ("ERA5_ERP", "SYN1DEG_ERP")],
            "remove_mean": False},
    "acc": {"series": ["ACC", "CERES", "ERA5", "SYN1DEG"],
            "pairs": [("ACC", "CERES"), ("ACC", "ERA5"), ("ACC", "SYN1DEG")],
            "remove_mean": True},
}

AXES = ["x", "y", "z"]
DETAIL = (3, 8)                    # time window of the detail plots [hours since start]
SPECTRUM_ZOOM = 20                 # upper limit of the zoomed spectrum [cycles per revolution]
REVS_PER_DAY = 15.2                # fallback if the orbital frequency cannot be estimated

UNIT, UNIT_LABEL = 1e-9, "nm/s²"   # all plots in nm/s², no offset/exponent scaling
BOX = dict(boxstyle="round", facecolor="white", alpha=0.85, edgecolor="0.7")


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


def load_and_align(entries):
    """Read all files and keep only epochs common to all of them (matched to 1 ms)."""
    raw = {name: read_groops_accelerometer(DATA_DIR / file) for name, (file, _) in entries.items()}
    keys = {name: np.round(t * 86400e3).astype(np.int64) for name, (t, _) in raw.items()}
    common = None
    for k in keys.values():
        common = k if common is None else np.intersect1d(common, k)
    if common is None or len(common) == 0:
        raise ValueError("no common epochs")
    data = {}
    for name, (t, a) in raw.items():
        idx = np.searchsorted(keys[name], common)
        data[name] = a[idx]
        if len(common) < len(t):
            print(f"  {name}: {len(t)} epochs, {len(t) - len(common)} not common to all files")
    t = common / 86400e3
    return t, data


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
    """Hours for short arcs, days for long time series."""
    span = t[-1] - t[0]
    if span <= 3:
        return (t - t[0]) * 24, "hours since start", 1.0
    return t - t[0], "days since start", 1 / 24  # factor converts hours -> axis unit


def finish(fig, axs, path, title, xlim=None, hour_lines=False):
    for a in np.atleast_1d(axs).flat:
        a.grid(alpha=0.3)
        a.ticklabel_format(axis="y", style="plain", useOffset=False)
        if xlim is not None:
            a.set_xlim(*xlim)
            if hour_lines:
                for h in range(int(np.floor(xlim[0])), int(np.ceil(xlim[1])) + 1):
                    a.axvline(h, color="0.5", lw=0.4, ls=":")
    fig.suptitle(title, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path, dpi=150)
    print(f"  saved {path.name}")


def plot_overview(t, data, labels, path, title, detail=None):
    x, xlabel, h2x = time_axis(t)
    fig, axs = plt.subplots(3, 1, figsize=(14, 9), sharex=True)
    for k, ax in enumerate(AXES):
        for name, a in data.items():
            axs[k].plot(x, a[:, k] / UNIT, lw=0.8, label=labels[name])
        axs[k].set_ylabel(f"{ax} [{UNIT_LABEL}]")
    axs[0].legend(loc="upper right", fontsize=8)
    axs[-1].set_xlabel(xlabel)
    finish(fig, axs, path, title)
    if detail:
        finish(fig, axs, path.with_stem(path.stem + "_detail"), title,
               xlim=(detail[0] * h2x, detail[1] * h2x), hour_lines=h2x == 1.0)
    plt.close(fig)


def plot_pair(t, a, b, label_a, label_b, diff, stats, path, title, detail=None):
    x, xlabel, h2x = time_axis(t)
    fig, axs = plt.subplots(3, 2, figsize=(14, 9.5), sharex=True)
    for k, ax in enumerate(AXES):
        st = stats[k]
        axs[k, 0].plot(x, b[:, k] / UNIT, lw=0.8, label=label_b)
        axs[k, 0].plot(x, a[:, k] / UNIT, lw=0.8, label=label_a)
        axs[k, 0].set_ylabel(f"{ax} [{UNIT_LABEL}]")
        axs[k, 0].text(0.01, 0.03, f"RMS {st['rms_b'] / UNIT:8.4f}  ({label_b})\nRMS {st['rms_a'] / UNIT:8.4f}  ({label_a})",
                       transform=axs[k, 0].transAxes, fontsize=7, family="monospace", va="bottom", bbox=BOX)
        axs[k, 1].plot(x, diff[:, k] / UNIT, lw=0.8, color="tab:red")
        axs[k, 1].set_ylabel(f"Δ{ax} [{UNIT_LABEL}]")
        axs[k, 1].text(0.01, 0.03,
                       f"mean {st['mean_diff'] / UNIT:8.4f}\nRMS  {st['rms_diff'] / UNIT:8.4f}\n"
                       f"max  {st['max_diff'] / UNIT:8.4f}\nrel. {st['rel']:8.1%}",
                       transform=axs[k, 1].transAxes, fontsize=7, family="monospace", va="bottom", bbox=BOX)
    axs[0, 0].legend(loc="upper right", fontsize=8)
    axs[0, 0].set_title("Accelerations (SRF)")
    axs[0, 1].set_title(f"Difference: {label_a} − {label_b}")
    axs[2, 0].set_xlabel(xlabel)
    axs[2, 1].set_xlabel(xlabel)
    finish(fig, axs, path, title)
    if detail:
        finish(fig, axs, path.with_stem(path.stem + "_detail"), title,
               xlim=(detail[0] * h2x, detail[1] * h2x), hour_lines=h2x == 1.0)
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
                axs[k].plot(f / revs_per_day, amp / UNIT, lw=0.7, label=label)
            axs[k].set_yscale("log")
            axs[k].set_ylabel(f"amplitude Δ{ax} [{UNIT_LABEL}]")
            axs[k].grid(alpha=0.3, which="both")
            if zoom is None:
                axs[k].set_xscale("log")
            else:
                axs[k].set_xlim(0, zoom)
                for n in range(1, int(zoom) + 1):  # orbit harmonics
                    axs[k].axvline(n, color="0.4", lw=0.5, ls=":")
                for m in range(1, int(zoom / hourly) + 1):  # harmonics of the hourly steps
                    axs[k].axvline(m * hourly, color="tab:orange", lw=0.6, ls="--")
            sec = axs[k].secondary_xaxis("top", functions=(lambda x: x * revs_per_day, lambda x: x / revs_per_day))
            if k == 0:
                sec.set_xlabel("cycles per day")
            else:
                sec.set_xticklabels([])
        handles, labels = axs[0].get_legend_handles_labels()
        if zoom is not None:
            handles += [plt.Line2D([], [], color="0.4", lw=0.5, ls=":"),
                        plt.Line2D([], [], color="tab:orange", lw=0.6, ls="--")]
            labels += ["orbit harmonics (n per rev)", "hourly harmonics (n × 24 per day)"]
        axs[0].legend(handles, labels, loc="upper right", fontsize=8)
        axs[-1].set_xlabel(xlabel)
        fig.suptitle(title + ("  (zoom)" if zoom else "") + "  |  Hann window", fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        out = path.with_stem(path.stem + suffix)
        fig.savefig(out, dpi=150)
        plt.close(fig)
        print(f"  saved {out.name}")


def plot_rms_summary(all_stats, path, title):
    """Bar chart: RMS of every difference, one panel per axis with its own scale."""
    labels = list(all_stats)
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    fig, axs = plt.subplots(1, 3, figsize=(14, 5))
    for k, ax in enumerate(AXES):
        vals = [all_stats[label][k]["rms_diff"] / UNIT for label in labels]
        bars = axs[k].bar(range(len(labels)), vals, color=colors[:len(labels)])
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


# ---------------------------------------------------------------- main

def run_comparison(name, cfg, detail):
    entries = {n: FILES[n] for n in cfg["series"]}
    missing = [file for file, _ in entries.values() if not (DATA_DIR / file).exists()]
    if missing:
        print(f"{name}: skipped, missing {', '.join(missing)}\n")
        return
    labels = {n: label for n, (_, label) in entries.items()}
    remove_mean = cfg["remove_mean"]

    out_dir = OUT_DIR / name
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"{name}: reading {len(entries)} files")
    t, data = load_and_align(entries)
    header = f"{len(t)} epochs, MJD {t[0]:.4f} - {t[-1]:.4f}"
    print(header + "\n")

    # overview of all series
    plot_overview(t, data, labels, out_dir / f"{name}_overview.png",
                  f"{name}: all series  |  {header}", detail)

    all_stats, diffs, csv_rows = {}, {}, []
    print(f"{'difference':<28} {'axis':>4} {'mean':>10} {'RMS':>10} {'max |d|':>10} {'rel.':>8}   [{UNIT_LABEL}]")
    for a_name, b_name in cfg["pairs"]:
        a, b = data[a_name], data[b_name]
        diff = a - b
        stats = pair_stats(a, b, diff)
        if remove_mean:
            diff = diff - np.nanmean(diff, axis=0)
            for k in range(3):
                stats[k]["rms_diff"] = rms(diff[:, k])
                stats[k]["max_diff"] = np.nanmax(np.abs(diff[:, k]))
                stats[k]["rel"] = stats[k]["rms_diff"] / stats[k]["rms_b"]
        label = f"{a_name} − {b_name}"
        all_stats[label], diffs[label] = stats, diff
        for k, ax in enumerate(AXES):
            s = stats[k]
            print(f"{label:<28} {ax:>4} {s['mean_diff'] / UNIT:10.4f} {s['rms_diff'] / UNIT:10.4f} "
                  f"{s['max_diff'] / UNIT:10.4f} {s['rel']:8.1%}")
            csv_rows.append({"difference": label, "axis": ax, **{key: s[key] for key in s}})
        norm_line = (f"|{b_name}| RMS {rms(np.linalg.norm(b, axis=1)) / UNIT:.4f} {UNIT_LABEL}, "
                     f"|diff| RMS {rms(np.linalg.norm(diff, axis=1)) / UNIT:.4f} {UNIT_LABEL}")
        plot_pair(t, a, b, labels[a_name], labels[b_name], diff, stats,
                  out_dir / f"{name}_{a_name}_minus_{b_name}.png",
                  f"{header}   |   {norm_line}" + ("   |   mean removed" if remove_mean else ""),
                  detail)

    # several differences against the same reference: overlay them (e.g. residuals of both models)
    if len(diffs) > 1:
        plot_overview(t, diffs, {lab: lab for lab in diffs}, out_dir / f"{name}_differences.png",
                      f"{name}: differences" + (" (mean removed)" if remove_mean else "") + f"  |  {header}", detail)

    revs_per_day = estimate_revolutions_per_day(t, data)
    print(f"  orbital frequency {revs_per_day:.3f} rev/day")
    plot_spectra(t, diffs, revs_per_day, out_dir / f"{name}_spectra.png", f"{name}: amplitude spectra of differences")
    plot_rms_summary(all_stats, out_dir / f"{name}_rms_summary.png", f"{name}: RMS of differences  |  {header}")
    with open(out_dir / f"{name}_stats.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(csv_rows[0]))
        writer.writeheader()
        writer.writerows(csv_rows)
    print(f"  saved {name}_stats.csv (values in m/s²)\n")


class Tee:
    """Write to the console and a log file at the same time."""
    def __init__(self, path):
        self.file = open(path, "w", encoding="utf-8")
        self.console = sys.stdout

    def write(self, text):
        self.console.write(text)
        self.file.write(text)

    def flush(self):
        self.console.flush()
        self.file.flush()

def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    log_path = OUT_DIR / "compare_erp_log.txt"
    tee = Tee(log_path)
    sys.stdout = tee
    try:
        for name, cfg in COMPARISONS.items():
            run_comparison(name, cfg, DETAIL)
    finally:
        sys.stdout = tee.console
        tee.file.close()
    print(f"log saved to {log_path}")


if __name__ == "__main__":
    main()