"""Beta angle of GRACE-FO over a period, from ITSG reduced-dynamic orbits.

beta = angle between the Sun direction and the orbit plane = arcsin(n · s)
  n: orbit normal (position x velocity), from the first epoch of each daily orbit file (CRF)
  s: Sun direction in the CRF, low-precision solar ephemeris (Astronomical Almanac, accuracy
     ~0.01 deg), rotated from mean equator/equinox of date to J2000 (IAU 1976 precession)
Sun declination: mean equator of date (season).

Uses a local orbit file if present, otherwise streams the first lines of the file from the ITSG server.

Usage:
    python -m evaluation.beta_angle                                   # 2026, every 2 days
    python -m evaluation.beta_angle --start 2025-06-01 --end 2026-12-31 --step 3
"""
import argparse
import csv
import gzip
import io
import urllib.error
import urllib.request
from datetime import date, timedelta

import matplotlib.pyplot as plt
import numpy as np
from tqdm import tqdm

from common import config
from common import plot_style as ps

BASE_URL = "https://ftp.tugraz.at/pub/ITSG/satelliteOrbitProducts/operational"
SATELLITE = "GRACEFO-1"
ORBIT_DIR = config.ORBIT_DIR           # from config.json
OUT_DIR = config.OUTPUT_DIR

# months already evaluated, shaded in the plot
EVALUATED = {}


def first_state(lines):
    """MJD, position, velocity of the first data line of a GROOPS orbit file."""
    for line in lines:
        if isinstance(line, bytes):
            line = line.decode()
        if line.startswith("#"):
            continue
        tokens = line.split()
        if len(tokens) < 7:     # header, type and count lines
            continue
        try:
            v = [float(x) for x in tokens[:7]]
        except ValueError:
            continue
        return v[0], np.array(v[1:4]), np.array(v[4:7])
    raise ValueError("no data line found")


def read_orbit_state(day):
    name = f"{SATELLITE}_reducedDynamicOrbit_{day.isoformat()}.txt"
    local = ORBIT_DIR / name
    if local.exists():
        with open(local) as f:
            return first_state(f)
    url = f"{BASE_URL}/{SATELLITE}/reducedDynamicOrbit/{day.year}/{name}.gz"
    with urllib.request.urlopen(url, timeout=60) as response:      # read only the first lines
        with gzip.GzipFile(fileobj=response) as gz:
            return first_state(io.TextIOWrapper(gz))


def sun_direction(mjd):
    """Unit vector to the Sun (equatorial, mean of date), Astronomical Almanac low-precision formula."""
    n = mjd + 2400000.5 - 2451545.0
    L = np.deg2rad(280.460 + 0.9856474 * n)
    g = np.deg2rad(357.528 + 0.9856003 * n)
    lam = L + np.deg2rad(1.915) * np.sin(g) + np.deg2rad(0.020) * np.sin(2 * g)
    eps = np.deg2rad(23.439 - 0.0000004 * n)
    return np.array([np.cos(lam), np.cos(eps) * np.sin(lam), np.sin(eps) * np.sin(lam)])


def precession_date_to_j2000(mjd):
    """Rotation mean equator/equinox of date -> J2000 (IAU 1976 precession, Lieske 1977)."""
    T = (mjd - 51544.5) / 36525.0
    as2r = np.deg2rad(1.0 / 3600.0)
    zeta  = (2306.2181 * T + 0.30188 * T**2 + 0.017998 * T**3) * as2r
    z     = (2306.2181 * T + 1.09468 * T**2 + 0.018203 * T**3) * as2r
    theta = (2004.3109 * T - 0.42665 * T**2 - 0.041833 * T**3) * as2r
    R3 = lambda a: np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]])
    R2 = lambda a: np.array([[np.cos(a), 0, -np.sin(a)], [0, 1, 0], [np.sin(a), 0, np.cos(a)]])
    return (R3(-z) @ R2(theta) @ R3(-zeta)).T      # P: J2000 -> date, transposed


def sun_direction_crf(mjd):
    """Unit vector to the Sun in the CRF (J2000); mjd scalar or array -> shape (3,) or (3, N)."""
    P = precession_date_to_j2000(np.mean(mjd))     # precession changes by ~0.14"/day
    return P @ sun_direction(mjd)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--start", type=date.fromisoformat, default=date(2026, 1, 1))
    parser.add_argument("--end", type=date.fromisoformat, default=date(2026, 12, 31))
    parser.add_argument("--step", type=int, default=2, help="days between samples")
    args = parser.parse_args()

    days = [args.start + timedelta(days=i) for i in range(0, (args.end - args.start).days + 1, args.step)]
    rows, missing = [], []
    for day in tqdm(days, desc="orbits", unit="day"):
        try:
            mjd, r, v = read_orbit_state(day)
        except (urllib.error.URLError, ValueError, OSError):
            missing.append(day.isoformat())
            continue
        n = np.cross(r, v)
        n /= np.linalg.norm(n)
        s = sun_direction_crf(mjd)
        beta = np.degrees(np.arcsin(np.clip(n @ s, -1, 1)))
        decl = np.degrees(np.arcsin(sun_direction(mjd)[2]))
        rows.append({"date": day.isoformat(), "mjd": mjd, "beta_deg": beta, "sun_declination_deg": decl})

    if not rows:
        raise SystemExit("no orbit files found")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tag = f"{args.start.isoformat()}_{args.end.isoformat()}"
    with open(OUT_DIR / f"beta_angle_{tag}.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    # monthly summary
    print(f"\n{'month':<8} {'beta min':>9} {'beta max':>9} {'|beta| mean':>12} {'Sun decl.':>10}")
    months = sorted({r["date"][:7] for r in rows})
    for m in months:
        b = np.array([r["beta_deg"] for r in rows if r["date"].startswith(m)])
        d = np.mean([r["sun_declination_deg"] for r in rows if r["date"].startswith(m)])
        mark = f"  <- {EVALUATED[m]}" if m in EVALUATED else ""
        print(f"{m:<8} {b.min():9.1f} {b.max():9.1f} {np.abs(b).mean():12.1f} {d:10.1f}{mark}")
    if missing:
        print(f"\nno orbit for {len(missing)} sample days: {', '.join(missing[:10])}{' ...' if len(missing) > 10 else ''}")

    # plot
    t = np.array([np.datetime64(r["date"]) for r in rows])
    beta = np.array([r["beta_deg"] for r in rows])
    decl = np.array([r["sun_declination_deg"] for r in rows])
    fig, ax = plt.subplots(figsize=(14, 5))
    ax.plot(t, beta, "o-", ms=3, lw=1, color=ps.COLORS["beta"], label="beta angle")
    ax.plot(t, decl, "--", lw=1, color=ps.COLORS["declination"], label="Sun declination (season)")
    for m, label in EVALUATED.items():
        start = np.datetime64(m + "-01")
        end = (start.astype("datetime64[M]") + 1).astype("datetime64[D]")
        ax.axvspan(start, end, color=ps.SHADE, zorder=0)
        ax.text(start + (end - start) / 2, ax.get_ylim()[1] * 0.92, label, ha="center", fontsize=9)
    ax.axhline(0, color=ps.ZERO, lw=0.6)
    ax.set_ylabel("angle [deg]")
    ax.set_title(f"{SATELLITE} beta angle  |  {args.start} ... {args.end}", fontsize=10)
    ax.grid(alpha=0.3)
    ps.legend_below(fig, *ax.get_legend_handles_labels(), fontsize=9)
    path = OUT_DIR / f"beta_angle_{tag}.png"
    fig.savefig(path, dpi=150)
    print(f"\nsaved {path}")


if __name__ == "__main__":
    main()
