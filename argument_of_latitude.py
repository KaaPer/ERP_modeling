"""Radial residuals and ERP differences of GRACE-FO as a function of the argument of latitude.

u      argument of latitude: angle in the orbit plane from the ascending node to the satellite,
       from the reduced-dynamic orbit (CRF), interpolated to the accelerometer epochs
u_sun  argument of latitude of the Sun projected onto the orbit plane (subsolar point of the orbit);
       the day side is centred on u_sun, the night side on u_sun + 180 deg

Per day and u bin (BIN deg):
  acc  relative change of the high-pass residual RMS (ACC - model) vs. ACC - CERES-clim [%]
       (filtered with the adjacent days as in compare_erp.py, excluded days from acc_excluded_days.csv)
  erp  mean of the signed ERP-only differences [nm/s^2]
-> map day x u, one panel per model; u_sun (solid) and u_sun + 180 deg (dotted) overlaid.

With --sun-relative the bins are in du = u - u_sun instead (0 = subsolar, 180 = antisolar).

Usage:
  python argument_of_latitude.py                       # acc, z, all days
  python argument_of_latitude.py --comparison erp
  python argument_of_latitude.py --axis x --sun-relative
  python argument_of_latitude.py --month 2026-01
"""
import argparse
import csv
import sys

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
from tqdm import tqdm

import compare_erp as ce
from beta_angle import ORBIT_DIR, SATELLITE, sun_direction

BIN = 5.0                                                     # bin width [deg]
EXCLUDED_CSV = ce.OUT_DIR / "all" / "period" / "acc_excluded_days.csv"
CLIP = {"acc": 60.0, "erp": 4.0}                              # colour range +- [% | nm/s^2]
MODELS = {"acc": [("ACC", "CERES-1h"), ("ACC", "ERA5-1h")],
          "erp": [("CERES-1h_ERP", "CERES-clim_ERP"), ("ERA5-1h_ERP", "CERES-clim_ERP"),
                  ("ERA5-1h_ERP", "CERES-1h_ERP")]}
SHORT = {"CERES-1h": "CERES-1h", "ERA5-1h": "ERA5-1h", "CERES-1h_ERP": "CERES-1h",
         "ERA5-1h_ERP": "ERA5-1h", "CERES-clim_ERP": "CERES-clim"}


# ---------------------------------------------------------------- geometry

def read_orbit(day):
    """MJD, position, velocity of a GROOPS orbit file (CRF)."""
    rows = []
    for line in (ORBIT_DIR / f"{SATELLITE}_reducedDynamicOrbit_{day}.txt").read_text().splitlines():
        tokens = line.split()
        if line.startswith("#") or len(tokens) < 7:
            continue
        try:
            rows.append([float(x) for x in tokens[:7]])
        except ValueError:                      # header lines
            continue
    d = np.array(rows)
    return d[:, 0], d[:, 1:4], d[:, 4:7]


def in_plane_angle(vec, node, perp):
    return np.arctan2(np.einsum("ij,ij->i", vec, perp), np.einsum("ij,ij->i", vec, node))


def argument_of_latitude(day, t):
    """u and u_sun [deg, 0..360) at the epochs t [MJD]."""
    mjd, r, v = read_orbit(day)
    n = np.cross(r, v)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    node = np.cross([0.0, 0.0, 1.0], n)
    node /= np.linalg.norm(node, axis=1, keepdims=True)
    perp = np.cross(n, node)                    # in plane, 90 deg ahead of the node
    u = np.unwrap(in_plane_angle(r, node, perp))
    u_sun = np.unwrap(in_plane_angle(sun_direction(mjd).T, node, perp))
    return (np.degrees(np.interp(t, mjd, u)) % 360, np.degrees(np.interp(t, mjd, u_sun)) % 360)


# ---------------------------------------------------------------- statistics

def binned(angle, x, how):
    nb = int(round(360 / BIN))
    idx = np.minimum((angle // BIN).astype(int), nb - 1)
    ok = np.isfinite(x)
    cnt = np.bincount(idx[ok], minlength=nb).astype(float)
    cnt[cnt == 0] = np.nan
    if how == "rms":
        return np.sqrt(np.bincount(idx[ok], weights=x[ok] ** 2, minlength=nb) / cnt)
    return np.bincount(idx[ok], weights=x[ok], minlength=nb) / cnt


def excluded_days():
    if not EXCLUDED_CSV.exists():
        print(f"warning: {EXCLUDED_CSV} not found, no days excluded")
        return set()
    with open(EXCLUDED_CSV) as f:
        return {row["day"] for row in csv.DictReader(f)}


def process(days, comparison, axis, sun_relative):
    cfg = ce.COMPARISONS[comparison]
    entries = {n: ce.FILES[n] for n in cfg["series"]}
    if comparison == "acc":
        skip = excluded_days()
        days = [d for d in days if d.name not in skip]
    ok, missing = ce.available_days(days, entries)
    if missing:
        print(f"missing files: {', '.join(d.name for d in missing)}")
    k = ce.AXES.index(axis)
    pairs = MODELS[comparison]
    maps = {p: [] for p in pairs}
    out_days, u_sun_day = [], []
    for i, d in enumerate(tqdm(ok, unit="day", file=sys.stderr)):
        mjd0 = (np.datetime64(d.name) - np.datetime64("1858-11-17")).astype(int)
        window = [d]
        if cfg.get("highpass_hours"):
            window = [x for x in ok[max(0, i - 1):i + 2]
                      if abs((np.datetime64(x.name) - np.datetime64(d.name)).astype(int)) <= 1]
        t, data = ce.load_and_align(window, entries)
        keep = (t >= mjd0 - 1e-9) & (t < mjd0 + 1 - 1e-9)
        try:
            u, u_sun = argument_of_latitude(d.name, t[keep])
        except (OSError, IndexError, ValueError) as e:
            print(f"{d.name}: no orbit ({e}), skipped")
            continue
        angle = (u - u_sun) % 360 if sun_relative else u
        if comparison == "acc":
            ref = None
            for a, b in [("ACC", "CERES-clim")] + pairs:
                diff = ce.highpass(t, data[a] - data[b], cfg["highpass_hours"])[keep, k]
                rms_bin = binned(angle, diff, "rms")
                if ref is None:
                    ref = rms_bin
                else:
                    maps[(a, b)].append(100 * (rms_bin / ref - 1))
        else:
            for a, b in pairs:
                maps[(a, b)].append(binned(angle, (data[a] - data[b])[keep, k] / ce.UNIT, "mean"))
        out_days.append(np.datetime64(d.name))
        u_sun_day.append(np.degrees(np.angle(np.mean(np.exp(1j * np.radians(u_sun))))) % 360)
    return np.array(out_days), np.array(u_sun_day), {p: np.array(m) for p, m in maps.items()}


# ---------------------------------------------------------------- plot

def plot(days, u_sun, maps, comparison, axis, sun_relative, path):
    # full calendar grid, missing / excluded days stay empty
    all_days = np.arange(days[0], days[-1] + np.timedelta64(1, "D"))
    col = (days - days[0]).astype(int)
    x_edges = mdates.date2num(np.append(all_days, all_days[-1] + np.timedelta64(1, "D")).astype("datetime64[s]").astype(object))
    y_edges = np.arange(0, 360 + BIN / 2, BIN)
    label = {"acc": "change of residual RMS [%]", "erp": f"mean difference [{ce.UNIT_LABEL}]"}[comparison]

    fig, axs = plt.subplots(len(maps), 1, figsize=(12, 3.2 * len(maps)), sharex=True, squeeze=False)
    for ax, ((a, b), m) in zip(axs[:, 0], maps.items()):
        grid = np.full((len(all_days), m.shape[1]), np.nan)
        grid[col] = m
        mesh = ax.pcolormesh(x_edges, y_edges, grid.T, cmap="RdBu_r",
                             vmin=-CLIP[comparison], vmax=CLIP[comparison], shading="flat")
        dates = mdates.date2num(days.astype("datetime64[s]").astype(object))
        if sun_relative:
            for y in (0, 180):
                ax.axhline(y, color="k", lw=0.6, ls="-" if y == 0 else ":")
            ax.set_ylabel(r"$u - u_\odot$ [deg]")
        else:
            ax.plot(dates, u_sun, ".", ms=1.5, color="k", label=r"$u_\odot$ (subsolar)")
            ax.plot(dates, (u_sun + 180) % 360, ".", ms=0.8, color="0.3", label=r"$u_\odot + 180^\circ$")
            ax.set_ylabel(r"$u$ [deg]")
        title = f"ACC − {SHORT[b]} vs. ACC − CERES-clim" if comparison == "acc" else f"{SHORT[a]} − {SHORT[b]}"
        ax.set_title(f"{title}  ({axis})", fontsize=10, loc="left")
        ax.set_ylim(0, 360)
        ax.set_yticks(range(0, 361, 90))
        fig.colorbar(mesh, ax=ax, label=label, pad=0.01)
    if not sun_relative:
        axs[0, 0].legend(loc="upper right", fontsize=8, markerscale=4)
    axs[-1, 0].xaxis.set_major_locator(mdates.MonthLocator())
    axs[-1, 0].xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(path.with_suffix(f".{ext}"), dpi=200)
    plt.close(fig)
    print(f"saved {path.with_suffix('.png')} (+ .pdf)")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--comparison", choices=["acc", "erp"], default="acc")
    parser.add_argument("--axis", choices=ce.AXES, default="z")
    parser.add_argument("--sun-relative", action="store_true", help="bins in u - u_sun instead of u")
    parser.add_argument("--month", help="YYYY-MM (default: all day directories)")
    args = parser.parse_args()

    period = None
    if args.month:
        first = np.datetime64(args.month + "-01")
        period = (str(first), str((first.astype("datetime64[M]") + 1).astype("datetime64[D]") - 1))
    days, u_sun, maps = process(ce.find_days(period), args.comparison, args.axis, args.sun_relative)
    if not len(days):
        raise SystemExit("no days processed")

    out = ce.OUT_DIR / (args.month or "all") / "argument_of_latitude"
    out.mkdir(parents=True, exist_ok=True)
    name = f"{args.comparison}_{args.axis}_{'du' if args.sun_relative else 'u'}"
    np.savez(out / f"{name}.npz", days=days.astype(str), u_sun=u_sun, bin=BIN,
             **{f"{a}_minus_{b}": m for (a, b), m in maps.items()})
    plot(days, u_sun, maps, args.comparison, args.axis, args.sun_relative, out / name)


if __name__ == "__main__":
    main()
