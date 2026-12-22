"""Asymmetry between the two terminator crossings of the sub-satellite point.

Uses the npz files written by argument_of_latitude.py with --sun-relative:
  acc_z_du.npz  relative change of the high-pass residual RMS per day and du bin [%]
  erp_z_du.npz  mean ERP-only difference per day and du bin [nm/s^2]

du = u - u_sun increases along the orbit, so the sub-satellite point crosses
  day -> night at du = 90 deg and night -> day at du = 270 deg.
For a cause that is symmetric about the Sun-orbit plane (hourly smearing of a correctly
time-tagged input, Lambertian reflection), f(90 + x) = f(270 - x).
A time-tag offset of the input shifts the terminator in one direction and breaks this symmetry.

Usage:
  python -m evaluation.argument_of_latitude --sun-relative
  python -m evaluation.argument_of_latitude --comparison erp --sun-relative
  python -m evaluation.terminator_asymmetry
"""
import numpy as np

from evaluation import compare_erp as ce

DIR = ce.OUT_DIR / "all" / "argument_of_latitude"
CLASSES = {"|beta| < 60": lambda b: np.abs(b) < 60,
           "|beta| >= 60": lambda b: np.abs(b) >= 60}
RANGE = 30.0                               # evaluated offsets from the crossing [deg]


def offsets(bin_width):
    """Start of each bin, as offset x from the crossing [deg]; x >= 0 lies on the night side."""
    return np.arange(-RANGE, RANGE, bin_width)


def profile(m, bin_width, centre, sign):
    """Mean over days of the bins covering offsets [x, x + bin_width) from the crossing.

    sign = +1: offsets counted with du (day -> night crossing at 90 deg),
    sign = -1: offsets counted against du (night -> day crossing at 270 deg),
    so that the same x denotes mirror-image bins about the Sun-orbit plane.
    """
    nb = m.shape[1]
    x = offsets(bin_width)
    if sign > 0:
        idx = np.floor((centre + x) / bin_width + 1e-9).astype(int)
    else:
        idx = np.floor((centre - x) / bin_width + 1e-9).astype(int) - 1
    return np.nanmean(m[:, idx % nb], axis=0)


def report(path):
    d = np.load(path)
    bin_width = float(d["bin"])
    keys = [k for k in d.files if "_minus_" in k]
    print(f"\n=== {path.name}  ({len(d['days'])} days, bin {bin_width:g} deg)")
    print("x [deg] = bin [x, x + bin) from the crossing, positive toward the night side")
    for cls, sel in CLASSES.items():
        mask = sel(d["beta"])
        print(f"\n--- {cls}: {mask.sum()} days")
        for k in keys:
            m = d[k][mask]
            # day -> night: night side at du > 90; night -> day: night side at du < 270
            d2n = profile(m, bin_width, 90.0, +1)
            n2d = profile(m, bin_width, 270.0, -1)
            print(f"\n{k}")
            print("     x   day->night  night->day     diff")
            for x, a, b in zip(offsets(bin_width), d2n, n2d):
                print(f"{x:6.1f}  {a:10.3f}  {b:10.3f}  {a - b:7.3f}")


def main():
    for name in ("acc_z_du.npz", "erp_z_du.npz"):
        path = DIR / name
        if path.exists():
            report(path)
        else:
            print(f"{path} not found, run argument_of_latitude.py first")


if __name__ == "__main__":
    main()
