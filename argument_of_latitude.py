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

With --sun-relative the bins are in du = u - u_sun instead (0 = subsolar, 180 = antisolar), and the
eclipse boundaries of a cylindrical Earth shadow are overlaid:
  cos(du_e) = -sqrt(1 - (R/r)^2) / cos(beta),   no eclipse for |beta| > arcsin(R/r)
with beta and the mean orbit radius r of each day.

Usage:
  python argument_of_latitude.py                       # acc, z, all days
  python argument_of_latitude.py --comparison erp
  python argument_of_latitude.py --axis x --sun-relative
  python argument_of_latitude.py --month 2026-01
  python argument_of_latitude.py --geometry            # only write the daily geometry file

--geometry writes one row per available orbit file to GEOMETRY_CSV (single source of the daily
beta angle for all scripts): beta = arcsin of the daily mean of n . s over all epochs of the orbit
file, declination = arcsin of the daily mean of s_z, radius = mean orbit radius, eclipse flag for
a cylindrical shadow (|sin beta| < R/r).
"""
import argparse
import csv
import sys

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
from tqdm import tqdm

import compare_erp as ce
from beta_angle import ORBIT_DIR, SATELLITE, sun_direction, sun_direction_crf

BIN = 5.0                                                     # bin width [deg]
EXCLUDED_CSV = ce.OUT_DIR / "all" / "period" / "acc_excluded_days.csv"
GEOMETRY_CSV = ce.OUT_DIR / "all" / "period" / "daily_geometry.csv"
CLIP = {"acc": 60.0, "erp": 4.0}                              # colour range +- [% | nm/s^2]
R_EARTH = 6378137.0                                           # radius of the shadow cylinder [m]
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


def normal_beta_radius(r, v, s):
    """Orbit normal per epoch, daily beta [deg] (arcsin of the mean of n . s) and mean orbit radius [m]."""
    n = np.cross(r, v)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    beta = np.degrees(np.arcsin(np.clip(np.mean(np.einsum("ij,ij->i", n, s)), -1, 1)))
    return n, beta, np.mean(np.linalg.norm(r, axis=1))


def argument_of_latitude(day, t):
    """u and u_sun [deg, 0..360) at the epochs t [MJD], beta [deg] and mean orbit radius [m] of the day."""
    mjd, r, v = read_orbit(day)
    s = sun_direction_crf(mjd).T
    n, beta, radius = normal_beta_radius(r, v, s)
    node = np.cross([0.0, 0.0, 1.0], n)
    node /= np.linalg.norm(node, axis=1, keepdims=True)
    perp = np.cross(n, node)                    # in plane, 90 deg ahead of the node
    u = np.unwrap(in_plane_angle(r, node, perp))
    u_sun = np.unwrap(in_plane_angle(s, node, perp))
    return (np.degrees(np.interp(t, mjd, u)) % 360, np.degrees(np.interp(t, mjd, u_sun)) % 360,
            beta, radius)


def daily_geometry(day):
    """beta, |beta|, solar declination [deg], mean orbit radius [m] and eclipse flag of one day."""
    mjd, r, v = read_orbit(day)
    s = sun_direction_crf(mjd).T
    _, beta, radius = normal_beta_radius(r, v, s)
    return {"day": day, "beta": beta, "abs_beta": abs(beta),
            "declination": np.degrees(np.arcsin(np.clip(np.mean(sun_direction(mjd)[2]), -1, 1))),
            "radius": radius, "eclipse": int(abs(np.sin(np.radians(beta))) < R_EARTH / radius),
            "epochs": len(mjd)}


def write_geometry(path=GEOMETRY_CSV):
    """Daily geometry of all orbit files in ORBIT_DIR -> csv."""
    files = sorted(ORBIT_DIR.glob(f"{SATELLITE}_reducedDynamicOrbit_*.txt"))
    rows = []
    for f in tqdm(files, unit="day", file=sys.stderr):
        day = f.stem.rsplit("_", 1)[-1]
        try:
            rows.append(daily_geometry(day))
        except (OSError, IndexError, ValueError) as e:
            print(f"{day}: no orbit ({e}), skipped")
    if not rows:
        raise SystemExit(f"no orbit files in {ORBIT_DIR}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fmt = {"beta": "{:.4f}", "abs_beta": "{:.4f}", "declination": "{:.4f}", "radius": "{:.1f}"}
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow({k: fmt[k].format(x) if k in fmt else x for k, x in row.items()})
    print(f"saved {path} ({len(rows)} days, {rows[0]['day']} .. {rows[-1]['day']})")


def eclipse_boundary(beta, radius):
    """du of shadow entry/exit [deg] for a cylindrical shadow; NaN if the orbit has no eclipse."""
    c = -np.sqrt(1 - (R_EARTH / radius) ** 2) / np.cos(np.radians(beta))
    du = np.where(np.abs(c) <= 1, np.degrees(np.arccos(np.clip(c, -1, 1))), np.nan)
    return du, 360 - du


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


def process(days, comparison, axis, sun_relative, period=None):
    cfg = ce.COMPARISONS[comparison]
    entries = {n: ce.FILES[n] for n in cfg["series"]}
    skip = excluded_days() if comparison == "acc" else set()
    ok, missing = ce.available_days(days, entries)   # all days: excluded days remain filter neighbours
    if missing:
        print(f"missing files: {', '.join(d.name for d in missing)}")
    k = ce.AXES.index(axis)
    pairs = MODELS[comparison]
    maps = {p: [] for p in pairs}
    out_days, u_sun_day, beta_day, radius_day = [], [], [], []
    for i, d in enumerate(tqdm(ok, unit="day", file=sys.stderr)):
        if d.name in skip or (period and not period[0] <= d.name <= period[1]):
            continue
        mjd0 = (np.datetime64(d.name) - np.datetime64("1858-11-17")).astype(int)
        window = [d]
        if cfg.get("highpass_hours"):
            window = [x for x in ok[max(0, i - 1):i + 2]
                      if abs((np.datetime64(x.name) - np.datetime64(d.name)).astype(int)) <= 1]
        t, data = ce.load_and_align(window, entries)
        keep = (t >= mjd0 - 1e-9) & (t < mjd0 + 1 - 1e-9)
        try:
            u, u_sun, beta, radius = argument_of_latitude(d.name, t[keep])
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
        beta_day.append(beta)
        radius_day.append(radius)
    geometry = {"u_sun": np.array(u_sun_day), "beta": np.array(beta_day), "radius": np.array(radius_day)}
    return np.array(out_days), geometry, {p: np.array(m) for p, m in maps.items()}


# ---------------------------------------------------------------- plot

def plot(days, geometry, maps, comparison, sun_relative, path):
    # full calendar grid, missing / excluded days stay empty
    one = np.timedelta64(1, "D")
    all_days = np.arange(days[0], days[-1] + one)
    col = (days - days[0]).astype(int)
    to_num = lambda d: mdates.date2num(d.astype("datetime64[s]").astype(object))
    x_edges = to_num(np.append(all_days, all_days[-1] + one))
    dates = to_num(days + np.timedelta64(12, "h"))          # overlay at mid-day
    y_edges = np.arange(0, 360 + BIN / 2, BIN)
    label = {"acc": "change of residual RMS [%]", "erp": f"mean difference [{ce.UNIT_LABEL}]"}[comparison]

    fig, axs = plt.subplots(len(maps), 1, figsize=(12, 3.0 * len(maps) + 0.5), sharex=True, squeeze=False)
    for i, (ax, m) in enumerate(zip(axs[:, 0], maps.values())):
        grid = np.full((len(all_days), m.shape[1]), np.nan)
        grid[col] = m
        mesh = ax.pcolormesh(x_edges, y_edges, grid.T, cmap="RdBu_r",
                             vmin=-CLIP[comparison], vmax=CLIP[comparison], shading="flat")
        if sun_relative:
            ax.axhline(180, color="k", lw=0.8, ls=":", label="antisolar")   # subsolar = 0 = 360
            entry, exit_ = eclipse_boundary(geometry["beta"], geometry["radius"])
            ax.plot(dates, entry, ".", ms=1.5, color="0.15", label="eclipse entry / exit")
            ax.plot(dates, exit_, ".", ms=1.5, color="0.15")
            ax.set_ylabel(r"$u - u_\odot$ [deg]")
        else:
            ax.plot(dates, geometry["u_sun"], ".", ms=1.5, color="k", label=r"$u_\odot$ (subsolar)")
            ax.plot(dates, (geometry["u_sun"] + 180) % 360, ".", ms=0.8, color="0.3",
                    label=r"$u_\odot + 180^\circ$ (antisolar)")
            ax.set_ylabel(r"$u$ [deg]")
        ax.text(0.005, 1.02, f"({chr(ord('a') + i)})", transform=ax.transAxes, ha="left", va="bottom")
        ax.set_ylim(0, 360)
        ax.set_yticks(range(0, 361, 90))
        fig.colorbar(mesh, ax=ax, label=label, pad=0.01)
    handles, labels = axs[0, 0].get_legend_handles_labels()
    axs[-1, 0].xaxis.set_major_locator(mdates.MonthLocator())
    axs[-1, 0].xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
    bottom = 0.45 / fig.get_figheight()                      # space for the legend [figure fraction]
    fig.tight_layout(rect=(0, bottom, 1, 1))
    fig.legend(handles, labels, loc="lower center", ncol=len(handles), frameon=False, markerscale=4,
               bbox_to_anchor=(0.5, 0))
    for ext in ("png", "pdf"):
        fig.savefig(path.with_suffix(f".{ext}"), dpi=200)
    plt.close(fig)
    print(f"saved {path.with_suffix('.png')} (+ .pdf)")
    print("panels: " + ", ".join(f"({chr(ord('a') + i)}) {SHORT.get(a, a)} − {SHORT[b]}"
                                 for i, (a, b) in enumerate(maps)))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--comparison", choices=["acc", "erp"], default="acc")
    parser.add_argument("--axis", choices=ce.AXES, default="z")
    parser.add_argument("--sun-relative", action="store_true", help="bins in u - u_sun instead of u")
    parser.add_argument("--month", help="YYYY-MM (default: all day directories)")
    parser.add_argument("--geometry", action="store_true", help="only write the daily geometry file")
    args = parser.parse_args()
    if args.geometry:
        write_geometry()
        return

    period = None
    if args.month:
        first = np.datetime64(args.month + "-01")
        period = (str(first), str((first.astype("datetime64[M]") + 1).astype("datetime64[D]") - 1))
    days, geometry, maps = process(ce.find_days(None), args.comparison, args.axis, args.sun_relative, period)
    if not len(days):
        raise SystemExit("no days processed")

    out = ce.OUT_DIR / (args.month or "all") / "argument_of_latitude"
    out.mkdir(parents=True, exist_ok=True)
    name = f"{args.comparison}_{args.axis}_{'du' if args.sun_relative else 'u'}"
    np.savez(out / f"{name}.npz", days=days.astype(str), bin=BIN, **geometry,
             **{f"{a}_minus_{b}": m for (a, b), m in maps.items()})
    plot(days, geometry, maps, args.comparison, args.sun_relative, out / name)


if __name__ == "__main__":
    main()
