"""Reflected shortwave flux of ERA5 and CERES SYN1deg-1H for one hour (thesis figure, section 4.1).

Panels: ERA5 (native 0.25 deg), CERES SYN1deg-1H (1 deg), ERA5 averaged to 1 deg minus CERES.
The hour is given by its start; ERA5 is selected by valid_time = start + 1 h (end of the hour),
CERES by time = start + 30 min (middle of the hour). Coastlines are drawn if cartopy is installed.

Usage:
    python plot_flux_maps.py                                   # defaults below
    python plot_flux_maps.py --hour 2026-04-17T12:00 --era5 <file.nc> --ceres <file.nc>
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

DATA_DIR = Path.home() / "Masterarbeit-Data"
ERA5_FILE = DATA_DIR / "ERA5/reanalysis-era5-single-levels_tisr-tsr-ttr_20251231h23-20260201h01.nc"
CERES_FILE = DATA_DIR / "CERES/CERES_SYN1deg-1H_Terra-Aqua-NOAA20_Ed4.2_Subset_20260101-20260131.nc"
HOUR = "2026-01-15T12:00"
PLOT_DIR = Path.home() / "Masterarbeit/Masterarbeit/Plots"
OUT = PLOT_DIR / "flux_maps"

CERES_EPOCH = np.datetime64("2000-03-01T00:00")

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9})


def era5_sw(path, hour):
    ds = xr.open_dataset(path)
    t = np.datetime64(hour) + np.timedelta64(1, "h")
    f = ds.sel(valid_time=t)
    sw = ((f["tisr"] - f["tsr"]) / 3600.0).values           # W/m², reflected shortwave
    lon = ds["longitude"].values
    lat = ds["latitude"].values
    ds.close()
    lon = np.where(lon >= 180, lon - 360, lon)
    order = np.argsort(lon)
    return lon[order], lat, sw[:, order]


def ceres_sw(path, hour):
    ds = xr.open_dataset(path, decode_times=False)
    t_mid = (np.datetime64(hour) + np.timedelta64(30, "m") - CERES_EPOCH) / np.timedelta64(1, "D")
    k = int(np.argmin(np.abs(ds["time"].values.astype(np.float64) - t_mid)))
    sw = ds["toa_sw_all_1h"].isel(time=k).values.astype(float)
    sw[sw < 0] = np.nan
    lon = ds["lon"].values
    lat = ds["lat"].values
    ds.close()
    lon = np.where(lon >= 180, lon - 360, lon)
    order = np.argsort(lon)
    return lon[order], lat, sw[:, order]


def block_mean_1deg(lon, lat, val, lon_c, lat_c):
    """Area-weighted (cos lat) mean of the 0.25 deg points inside each 1 deg cell (for the difference panel)."""
    lon_g, lat_g = np.meshgrid(lon, lat)
    i = np.clip(np.floor(lat_g + 90).astype(int), 0, 179)        # row index, south -> north
    k = np.clip(np.floor(lon_g + 180).astype(int), 0, 359)
    w = np.cos(np.deg2rad(lat_g))
    num = np.zeros((180, 360)); den = np.zeros((180, 360))
    np.add.at(num, (i, k), w * val)
    np.add.at(den, (i, k), w)
    mean = num / np.where(den > 0, den, np.nan)
    # reorder to the CERES coordinates
    ri = np.floor(lat_c + 90).astype(int); rk = np.floor(lon_c + 180).astype(int)
    return mean[np.ix_(ri, rk)]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--hour", default=HOUR, help="start of the hour, YYYY-MM-DDTHH:MM (UTC)")
    parser.add_argument("--era5", type=Path, default=ERA5_FILE)
    parser.add_argument("--ceres", type=Path, default=CERES_FILE)
    args = parser.parse_args()

    lon_e, lat_e, sw_e = era5_sw(args.era5, args.hour)
    lon_c, lat_c, sw_c = ceres_sw(args.ceres, args.hour)
    diff = block_mean_1deg(lon_e, lat_e, sw_e, lon_c, lat_c) - sw_c

    try:
        import cartopy.crs as ccrs
        proj = ccrs.PlateCarree()
        kw = {"subplot_kw": {"projection": proj}}
    except ImportError:
        ccrs, kw = None, {}

    fig, axs = plt.subplots(3, 1, figsize=(6.3, 9.0), **kw)
    vmax = np.nanpercentile(np.concatenate([sw_e.ravel(), sw_c.ravel()]), 99.5)
    dmax = np.nanpercentile(np.abs(diff), 99)
    panels = [
        (lon_e, lat_e, sw_e, "Greys_r", 0, vmax, "(a) ERA5, $0.25^\\circ$", r"$P_{\mathrm{r}}$ [W/m$^2$]"),
        (lon_c, lat_c, sw_c, "Greys_r", 0, vmax, "(b) CERES SYN1deg-1H, $1^\\circ$", r"$P_{\mathrm{r}}$ [W/m$^2$]"),
        (lon_c, lat_c, diff, "RdBu_r", -dmax, dmax, "(c) ERA5 ($1^\\circ$ block mean) $-$ CERES", r"$\Delta P_{\mathrm{r}}$ [W/m$^2$]"),
    ]
    for ax, (lon, lat, val, cmap, vmin, vmx, title, clabel) in zip(axs, panels):
        extra = {"transform": ccrs.PlateCarree()} if ccrs else {}
        im = ax.pcolormesh(lon, lat, val, cmap=cmap, vmin=vmin, vmax=vmx, shading="nearest", rasterized=True, **extra)
        if ccrs:
            ax.coastlines(lw=0.4, color="tab:orange" if cmap == "Greys_r" else "black")
            ax.set_global()
        else:
            ax.set_xlim(-180, 180); ax.set_ylim(-90, 90); ax.set_aspect("equal")
            ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-90, 91, 30))
            ax.set_xlabel(r"longitude $\theta_{\mathrm{g}}$ [$^\circ$]"); ax.set_ylabel(r"latitude $\phi_{\mathrm{g}}$ [$^\circ$]")
        ax.set_title(title, fontsize=9, loc="left")
        cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.02)
        cb.set_label(clabel)

    w_c = np.cos(np.deg2rad(lat_c))[:, None] * np.ones_like(sw_c)
    ok = np.isfinite(diff)
    print(f"hour {args.hour} UTC")
    print(f"  area-weighted mean ERA5 (1 deg) {np.nansum((diff + sw_c)[ok] * w_c[ok]) / w_c[ok].sum():.1f} W/m², "
          f"CERES {np.nansum(sw_c[ok] * w_c[ok]) / w_c[ok].sum():.1f} W/m², "
          f"RMS of difference {np.sqrt(np.nansum(diff[ok] ** 2 * w_c[ok]) / w_c[ok].sum()):.1f} W/m²")
    fig.suptitle(f"Reflected shortwave flux, {args.hour.replace('T', ' ')}"
                 f"–{(np.datetime64(args.hour) + np.timedelta64(1, 'h')).astype(str)[11:16]} UTC", fontsize=10)
    fig.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT.with_suffix("." + ext), dpi=200)
    print(f"saved {OUT}.pdf/.png")


if __name__ == "__main__":
    main()
