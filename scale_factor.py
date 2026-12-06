"""Scale factor of the hourly ERP change, estimated from the accelerometer residuals.

Per day and model m (CERES-1h, ERA5-1h), on the high-pass filtered radial series:

  r0      = ACC - full_clim                residual with the CERES climatology
  delta_m = full_m - full_clim             change of the model by the hourly input (ERP only differs)
  r0      = k_m * delta_m + eps            least squares, no offset (both series are high-pass filtered)

  k_m     = <r0, delta_m> / <delta_m, delta_m>
            k = 1: the accelerometer confirms the change; 0 < k < 1: right direction, too large;
            k <= 0: no trace of the change or the opposite direction
  rho_m   = correlation of r0 and delta_m  (share of the residual the change accounts for)

The daily relative change of the residual RMS follows exactly from k:
  RMS^2(r0 - delta) = RMS^2(r0) - (2k - 1) RMS^2(delta)   -> smaller residual iff k > 0.5
The script checks this identity against the directly computed change.

Joint fit r0 = k1 delta_CERES + k2 delta_ERA5: weights of a blended input (collinear when the two
changes are similar, see corr_deltas).

Each fit is done twice: on all epochs and without the eclipse transitions (+- MASK_DEG around shadow
entry and exit, cylindrical shadow as in argument_of_latitude.py), where SRP errors share the
day/night pattern of delta. Standard errors: jackknife over revolutions (delete one revolution).

beta, declination, mean orbit radius and eclipse flag per day come from the daily geometry file
(argument_of_latitude.py --geometry). Summary classes: |beta| bins below 60 deg, then eclipsed
(|beta| >= 60 deg) and eclipse-free days.

Usage:
  python scale_factor.py                 # z, all day directories
  python scale_factor.py --axis x
  python scale_factor.py --month 2026-01
"""
import argparse
import csv
import sys

import matplotlib.pyplot as plt
import numpy as np
from tqdm import tqdm

import argument_of_latitude as aol
import compare_erp as ce

MODELS = ["CERES-1h", "ERA5-1h"]
REFERENCE = "CERES-clim"
MASK_DEG = 5.0                       # half width of the masked eclipse transitions [deg of u], ~80 s
BETA_BINS = [0, 20, 40, 60]          # |beta| classes below 60 deg; above: eclipsed / eclipse-free days
COLORS = {"CERES-1h": "tab:blue", "ERA5-1h": "tab:orange"}


# ---------------------------------------------------------------- estimation

def fit(r0, deltas, rev):
    """Least squares r0 = sum k_i delta_i (no offset); jackknife SE over revolutions.
    deltas: [n, p]; rev: revolution index per epoch. Returns k [p], se [p]."""
    A = deltas.T @ deltas
    b = deltas.T @ r0
    k = np.linalg.solve(A, b)
    revs = np.unique(rev)
    if len(revs) < 3:
        return k, np.full_like(k, np.nan)
    jack = []
    for i in revs:
        m = rev == i
        jack.append(np.linalg.solve(A - deltas[m].T @ deltas[m], b - deltas[m].T @ r0[m]))
    jack = np.array(jack)
    n = len(revs)
    se = np.sqrt((n - 1) / n * np.sum((jack - jack.mean(axis=0)) ** 2, axis=0))
    return k, se


def load_geometry(path=aol.GEOMETRY_CSV):
    """day -> {beta, declination, radius, eclipse} from the daily geometry file."""
    if not path.exists():
        raise SystemExit(f"{path} not found, run argument_of_latitude.py --geometry first")
    with open(path) as f:
        return {r["day"]: {"beta": float(r["beta"]), "declination": float(r["declination"]),
                           "radius": float(r["radius"]), "eclipse": bool(int(r["eclipse"]))}
                for r in csv.DictReader(f)}


def classes(c):
    """(label, mask) per summary class: |beta| bins below BETA_BINS[-1], then eclipsed and eclipse-free."""
    ab, ecl = c["abs_beta"], c["eclipse"].astype(bool)
    out = [(f"{lo}-{hi}", (ab >= lo) & (ab < hi)) for lo, hi in zip(BETA_BINS[:-1], BETA_BINS[1:])]
    return out + [(f">={BETA_BINS[-1]} ecl.", (ab >= BETA_BINS[-1]) & ecl), ("eclipse-free", ~ecl)]


def eclipse_mask(day, t, geo):
    """True for epochs outside the eclipse transitions (beta and radius from the geometry file)."""
    u, u_sun, _, _ = aol.argument_of_latitude(day, t)
    du = (u - u_sun) % 360
    entry, exit_ = aol.eclipse_boundary(geo["beta"], geo["radius"])
    keep = np.ones(len(t), bool)
    if np.isfinite(entry):
        for b in (entry, exit_):
            keep &= np.abs((du - b + 180) % 360 - 180) > MASK_DEG
    return keep


def process(days, axis, period=None):
    cfg = ce.COMPARISONS["acc"]
    entries = {n: ce.FILES[n] for n in ["ACC", REFERENCE] + MODELS}
    skip = aol.excluded_days()
    geometry = load_geometry()
    ok, missing = ce.available_days(days, entries)   # all days: excluded days remain filter neighbours
    if missing:
        print(f"missing files: {', '.join(d.name for d in missing)}")
    k_axis = ce.AXES.index(axis)
    rows = []
    for i, d in enumerate(tqdm(ok, unit="day", file=sys.stderr)):
        if d.name in skip or (period and not period[0] <= d.name <= period[1]):
            continue
        if d.name not in geometry:
            print(f"{d.name}: not in {aol.GEOMETRY_CSV.name}, skipped")
            continue
        geo = geometry[d.name]
        mjd0 = (np.datetime64(d.name) - np.datetime64("1858-11-17")).astype(int)
        window = [x for x in ok[max(0, i - 1):i + 2]
                  if abs((np.datetime64(x.name) - np.datetime64(d.name)).astype(int)) <= 1]
        t, data = ce.load_and_align(window, entries)
        day = (t >= mjd0 - 1e-9) & (t < mjd0 + 1 - 1e-9)
        hp = lambda x: ce.highpass(t, x, cfg["highpass_hours"])[day, k_axis] / ce.UNIT
        r0 = hp(data["ACC"] - data[REFERENCE])
        deltas = np.column_stack([hp(data[m] - data[REFERENCE]) for m in MODELS])
        td = t[day]
        try:
            outside = eclipse_mask(d.name, td, geo)
        except (OSError, IndexError, ValueError) as e:
            print(f"{d.name}: no orbit ({e}), skipped")
            continue
        rev = np.floor((td - mjd0) * ce.REVS_PER_DAY).astype(int)
        good = np.isfinite(r0) & np.all(np.isfinite(deltas), axis=1)

        row = {"day": d.name, "beta": geo["beta"], "abs_beta": abs(geo["beta"]), "declination": geo["declination"],
               "radius": geo["radius"], "eclipse": geo["eclipse"],
               "rms_r0": np.sqrt(np.mean(r0[good] ** 2)),
               "corr_deltas": np.corrcoef(deltas[good, 0], deltas[good, 1])[0, 1]}
        for tag, sel in (("", good), ("_masked", good & outside)):
            for j, m in enumerate(MODELS):
                (k,), (se,) = fit(r0[sel], deltas[sel, j:j + 1], rev[sel])
                row[f"k_{m}{tag}"], row[f"k_se_{m}{tag}"] = k, se
                row[f"rho_{m}{tag}"] = np.corrcoef(r0[sel], deltas[sel, j])[0, 1]
            kj, sej = fit(r0[sel], deltas[sel], rev[sel])
            for j, m in enumerate(MODELS):
                row[f"kjoint_{m}{tag}"], row[f"kjoint_se_{m}{tag}"] = kj[j], sej[j]
        for j, m in enumerate(MODELS):
            rms_d = np.sqrt(np.mean(deltas[good, j] ** 2))
            r1 = r0[good] - deltas[good, j]
            row[f"rms_delta_{m}"] = rms_d
            row[f"change_{m}"] = 100 * (np.sqrt(np.mean(r1 ** 2)) / row["rms_r0"] - 1)
            row[f"change_pred_{m}"] = 100 * (np.sqrt(1 - (2 * row[f"k_{m}"] - 1) * rms_d ** 2
                                                      / row["rms_r0"] ** 2) - 1)
        rows.append(row)
    return rows


# ---------------------------------------------------------------- output

def to_columns(rows):
    return {key: np.array([r[key] for r in rows]) for key in rows[0]}


def write_csv(c, path):
    keys = list(c)
    with open(path, "w") as f:
        f.write(",".join(keys) + "\n")
        for i in range(len(c["day"])):
            f.write(",".join(str(c[k][i]) if isinstance(c[k][i], (str, np.str_)) else f"{c[k][i]:.6g}"
                             for k in keys) + "\n")


def summary(c):
    lines = [f"identity check: max |change - change_pred| = "
             f"{max(np.nanmax(np.abs(c[f'change_{m}'] - c[f'change_pred_{m}'])) for m in MODELS):.2e} %",
             f"days: {len(c['day'])}, eclipse-free: {int(np.sum(~c['eclipse']))}", ""]
    head = f"{'class':>13} {'n':>4}"
    for m in MODELS:
        head += f" | {m:>8}: k (masked)   rho   k<0.5"
    head += " | joint k CERES, ERA5"
    lines.append(head)
    for name, sel in classes(c):
        if not sel.any():
            continue
        line = f"{name:>13} {sel.sum():>4}"
        for m in MODELS:
            line += (f" | {np.median(c[f'k_{m}'][sel]):>6.2f} ({np.median(c[f'k_{m}_masked'][sel]):>5.2f})"
                     f"  {np.median(c[f'rho_{m}'][sel]):>5.2f}  {np.sum(c[f'k_{m}'][sel] < 0.5):>3}/{sel.sum():<3}")
        line += (f" | {np.median(c['kjoint_CERES-1h'][sel]):>6.2f}, {np.median(c['kjoint_ERA5-1h'][sel]):>5.2f}"
                 f"  (corr deltas {np.median(c['corr_deltas'][sel]):.2f})")
        lines.append(line)
    lines.append("medians per class; k (masked): without eclipse transitions")
    return "\n".join(lines)


def plot(c, axis, path):
    threshold = np.degrees(np.arcsin(aol.R_EARTH / np.median(c["radius"])))
    cls = [sel for _, sel in classes(c) if sel.any()]
    centers = [np.median(c["abs_beta"][sel]) for sel in cls]   # class medians plotted at the median |beta|
    fig, axs = plt.subplots(2, len(MODELS), figsize=(12, 7), sharex=True, sharey="row")
    for j, m in enumerate(MODELS):
        for row, (key, ylabel) in enumerate([(f"k_{m}", "scale factor $k_m$"),
                                             (f"rho_{m}", r"correlation $\mathrm{corr}(v_{\mathrm{clim}}, d_m)$")]):
            ax = axs[row, j]
            ax.scatter(c["abs_beta"], c[key], s=6, color=COLORS[m], alpha=0.5, lw=0)
            med = [np.median(c[key][sel]) for sel in cls]
            ax.plot(centers, med, "ks-", ms=5, lw=1, label="median per class")
            for y, ls in ((0, "-"), (0.5, "--"), (1, ":")) if row == 0 else ((0, "-"),):
                ax.axhline(y, color="0.4", lw=0.7, ls=ls)
            ax.axvline(threshold, color="0.4", lw=0.7, ls="-.")
            ax.set_ylabel(ylabel if j == 0 else "")
            ax.text(0.01, 1.02, f"({chr(ord('a') + 2 * row + j)})", transform=ax.transAxes, va="bottom")
        axs[1, j].set_xlabel(r"$|\beta|$ [deg]")
    axs[0, 0].set_ylim(-1, 2)
    axs[1, 0].set_ylim(-0.5, 1)
    handles, labels = axs[0, 0].get_legend_handles_labels()
    handles += [plt.Line2D([], [], color="0.4", ls=":", lw=0.7), plt.Line2D([], [], color="0.4", ls="--", lw=0.7),
                plt.Line2D([], [], color="0.4", ls="-.", lw=0.7)]
    labels += [r"$k_m = 1$ (change confirmed)", r"$k_m = 0.5$ (no change of the RMS)",
               rf"eclipse threshold {threshold:.1f}$^\circ$"]
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False)
    for ext in ("png", "pdf"):
        fig.savefig(path.with_suffix(f".{ext}"), dpi=200)
    plt.close(fig)
    print(f"saved {path.with_suffix('.png')} (+ .pdf)")
    print("panels: (a) k CERES-1h, (b) k ERA5-1h, (c) rho CERES-1h, (d) rho ERA5-1h")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--axis", choices=ce.AXES, default="z")
    parser.add_argument("--month", help="YYYY-MM (default: all day directories)")
    args = parser.parse_args()

    period = None
    if args.month:
        first = np.datetime64(args.month + "-01")
        period = (str(first), str((first.astype("datetime64[M]") + 1).astype("datetime64[D]") - 1))
    rows = process(ce.find_days(None), args.axis, period)
    if not rows:
        raise SystemExit("no days processed")
    c = to_columns(rows)

    out = ce.OUT_DIR / (args.month or "all") / "scale_factor"
    out.mkdir(parents=True, exist_ok=True)
    write_csv(c, out / f"scale_factor_{args.axis}.csv")
    text = summary(c)
    (out / f"scale_factor_{args.axis}_summary.txt").write_text(text + "\n")
    print(text)
    plot(c, args.axis, out / f"scale_factor_{args.axis}")


if __name__ == "__main__":
    main()