from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

DATA_DIR = Path(r"C:\Uni\Masterarbeit\Data")
FILE_CERES = DATA_DIR / "simulate-accelerometer_CERES.txt"
FILE_ERA5 = DATA_DIR / "simulate-accelerometer_ERA5.txt"
OUT_PLOT = DATA_DIR / "erp_ceres_vs_era5.png"

AXES = ["x", "y", "z"]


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


def main():
    t_ceres, a_ceres = read_groops_accelerometer(FILE_CERES)
    t_era5, a_era5 = read_groops_accelerometer(FILE_ERA5)

    if len(t_ceres) != len(t_era5) or np.max(np.abs(t_ceres - t_era5)) > 1e-8:
        raise ValueError("epochs of the two files do not match")

    diff = a_era5 - a_ceres
    hours = (t_ceres - t_ceres[0]) * 24

    # statistics
    rms = lambda v: np.sqrt(np.mean(v**2))
    header = f"{len(t_ceres)} epochs, MJD {t_ceres[0]:.4f} - {t_ceres[-1]:.4f}"
    print(header + "\n")
    print(f"{'axis':>4} {'RMS CERES':>12} {'RMS ERA5':>12} {'mean diff':>12} {'RMS diff':>12} {'max |diff|':>12} {'rel. diff':>10}")
    stats = []
    for k, ax in enumerate(AXES):
        s_ax = {
            "rms_ceres": rms(a_ceres[:, k]),
            "rms_era5": rms(a_era5[:, k]),
            "mean_diff": np.mean(diff[:, k]),
            "rms_diff": rms(diff[:, k]),
            "max_diff": np.max(np.abs(diff[:, k])),
        }
        s_ax["rel"] = s_ax["rms_diff"] / s_ax["rms_ceres"]
        stats.append(s_ax)
        print(f"{ax:>4} {s_ax['rms_ceres']:12.3e} {s_ax['rms_era5']:12.3e} {s_ax['mean_diff']:12.3e} "
              f"{s_ax['rms_diff']:12.3e} {s_ax['max_diff']:12.3e} {s_ax['rel']:10.1%}")
    norm_ceres = np.linalg.norm(a_ceres, axis=1)
    norm_diff = np.linalg.norm(diff, axis=1)
    norm_line = (f"|a| RMS CERES {rms(norm_ceres):.3e} m/s², |diff| RMS {rms(norm_diff):.3e} m/s² "
                 f"({rms(norm_diff) / rms(norm_ceres):.1%})")
    print("\n" + norm_line)

    # plot: both models and difference per axis, statistics as text boxes
    fig, axs = plt.subplots(3, 2, figsize=(14, 9.5), sharex=True)
    box = dict(boxstyle="round", facecolor="white", alpha=0.85, edgecolor="0.7")
    for k, ax in enumerate(AXES):
        st = stats[k]
        axs[k, 0].plot(hours, a_ceres[:, k], lw=0.8, label="CERES (albedo climatology)")
        axs[k, 0].plot(hours, a_era5[:, k], lw=0.8, label="ERA5 (hourly flux)")
        axs[k, 0].set_ylabel(f"{ax} [m/s²]")
        axs[k, 0].text(0.01, 0.03, f"RMS CERES {st['rms_ceres']:.3e}\nRMS ERA5  {st['rms_era5']:.3e}",
                       transform=axs[k, 0].transAxes, fontsize=7, family="monospace", va="bottom", bbox=box)
        axs[k, 1].plot(hours, diff[:, k], lw=0.8, color="tab:red")
        for h in range(25):
            axs[k, 1].axvline(h, color="0.5", lw=0.4, ls=":")
        axs[k, 1].set_ylabel(f"Δ{ax} ERA5−CERES [m/s²]")
        axs[k, 1].text(0.01, 0.03,
                       f"mean {st['mean_diff']:.3e}\nRMS  {st['rms_diff']:.3e}\n"
                       f"max  {st['max_diff']:.3e}\nrel. {st['rel']:.1%}",
                       transform=axs[k, 1].transAxes, fontsize=7, family="monospace", va="bottom", bbox=box)
        for a in axs[k]:
            a.grid(alpha=0.3)
    axs[0, 0].legend(loc="upper right", fontsize=8)
    axs[0, 0].set_title("ERP acceleration (SRF)")
    axs[0, 1].set_title("Difference")
    axs[2, 0].set_xlabel("hours since arc start")
    axs[2, 1].set_xlabel("hours since arc start")
    fig.suptitle(f"{header}   |   {norm_line}", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(OUT_PLOT, dpi=150)
    print(f"\nplot saved to {OUT_PLOT}")
    for a in axs.flat:
        a.set_xlim(3, 8)
    out_detail = OUT_PLOT.with_stem(OUT_PLOT.stem + "_detail")
    fig.savefig(out_detail, dpi=150)
    print(f"\ndetail plot saved to {out_detail}")

if __name__ == "__main__":
    main()
