"""Difference of the reflected shortwave exitance ERA5 - CERES SYN1deg-1H for one hour, saved as netCDF.

ERA5 (0.25 deg) is averaged to the 1 deg CERES cells by area-weighted overlap, as in the GROOPS
program GriddedDataTimeSeries2Era5Flux, then CERES is subtracted. The hour is given by its start; ERA5 is selected by valid_time = start + 1 h
(end of the hour), CERES by time = start + 30 min (middle of the hour).

Output: <output_dir>/flux_difference_<YYYYMMDD>T<HHMM>.nc with M_r_diff(lat, lon) in W/m², lon -179.5...179.5,
lat -89.5...89.5.

Usage:
    python -m figures.flux_difference                                  # 2026-01-15 11:00-12:00 UTC, January files
    python -m figures.flux_difference --hour 2026-04-17T12:00 --era5 <file.nc> --ceres <file.nc>
"""
import argparse
from pathlib import Path

import numpy as np
import xarray as xr

from common import config

ERA5_FILE = config.ERA5_DIR / "reanalysis-era5-single-levels_tisr-tsr-ttr_20260101h01-20260201h00.nc"
CERES_FILE = config.CERES_DIR / "CERES_SYN1deg-1H_Terra-Aqua-NOAA20_Ed4.2_Subset_20260101-20260131.nc"
HOUR = "2026-01-15T11:00"
PLOT_DIR = config.OUTPUT_DIR

CERES_EPOCH = np.datetime64("2000-03-01T00:00")


def era5_mr(path, hour):
    """Reflected SW exitance M_r = (tisr - tsr) / 3600 s of the hour, lon -180...180."""
    ds = xr.open_dataset(path)
    f = ds.sel(valid_time=np.datetime64(hour) + np.timedelta64(1, "h"))
    mr = ((f["tisr"] - f["tsr"]) / 3600.0).values
    lon, lat = ds["longitude"].values, ds["latitude"].values
    ds.close()
    lon = np.where(lon >= 180, lon - 360, lon)
    order = np.argsort(lon)
    return lon[order], lat, mr[:, order]


def ceres_mr(path, hour):
    """CERES toa_sw_all_1h of the hour, lon -180...180, lat south -> north; fill values -> NaN."""
    ds = xr.open_dataset(path, decode_times=False)
    t_mid = (np.datetime64(hour) + np.timedelta64(30, "m") - CERES_EPOCH) / np.timedelta64(1, "D")
    k = int(np.argmin(np.abs(ds["time"].values.astype(np.float64) - t_mid)))
    mr = ds["toa_sw_all_1h"].isel(time=k).values.astype(float)
    lon, lat = ds["lon"].values, ds["lat"].values
    ds.close()
    mr[mr < 0] = np.nan
    lon = np.where(lon >= 180, lon - 360, lon)
    order_lon, order_lat = np.argsort(lon), np.argsort(lat)
    return lon[order_lon], lat[order_lat], mr[np.ix_(order_lat, order_lon)]


def overlap_1d(lo_in, hi_in, lo_out, hi_out):
    """Overlap lengths [deg] of input intervals (columns) with output intervals (rows), >= 0."""
    return np.clip(np.minimum(hi_in[None, :], hi_out[:, None]) - np.maximum(lo_in[None, :], lo_out[:, None]), 0, None)


def overlap_mean(lon, lat, val, lon_c, lat_c, res_out=1.0):
    """Area-weighted mean of the ERA5 field on the output cells centred at lat_c, lon_c.

    As in GriddedDataTimeSeries2Era5Flux: every ERA5 point is a cell of the input resolution
    (bounds clipped at the poles), weighted by its overlap area with each output cell on the
    unit sphere, dlambda * (sin phi_top - sin phi_bottom). Longitudes wrap at +-180 deg.
    """
    res_in = float(np.median(np.abs(np.diff(lat))))
    # latitude: overlap in sin(phi)
    s = lambda deg: np.sin(np.deg2rad(deg))
    top_in, bot_in = np.minimum(lat + res_in / 2, 90.0), np.maximum(lat - res_in / 2, -90.0)
    top_out, bot_out = lat_c + res_out / 2, lat_c - res_out / 2
    w_lat = np.clip(s(np.minimum(top_in[None, :], top_out[:, None]))
                    - s(np.maximum(bot_in[None, :], bot_out[:, None])), 0, None)
    # longitude: overlap in deg, input cells shifted by -360, 0, +360 for the wrap at +-180
    w_lon = sum(overlap_1d(lon - res_in / 2 + shift, lon + res_in / 2 + shift, lon_c - res_out / 2, lon_c + res_out / 2)
                for shift in (-360.0, 0.0, 360.0))
    ok = np.isfinite(val)
    num = w_lat @ np.where(ok, val, 0.0) @ w_lon.T
    den = w_lat @ ok.astype(float) @ w_lon.T
    return num / np.where(den > 0, den, np.nan)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--hour", default=HOUR, help="start of the hour, YYYY-MM-DDTHH:MM (UTC)")
    parser.add_argument("--era5", type=Path, default=ERA5_FILE)
    parser.add_argument("--ceres", type=Path, default=CERES_FILE)
    args = parser.parse_args()

    lon_e, lat_e, mr_e = era5_mr(args.era5, args.hour)
    lon_c, lat_c, mr_c = ceres_mr(args.ceres, args.hour)
    diff = overlap_mean(lon_e, lat_e, mr_e, lon_c, lat_c) - mr_c

    w = np.cos(np.deg2rad(lat_c))[:, None] * np.ones_like(diff)
    ok = np.isfinite(diff)
    mean = np.sum(diff[ok] * w[ok]) / w[ok].sum()
    rms = np.sqrt(np.sum(diff[ok] ** 2 * w[ok]) / w[ok].sum())

    hour = np.datetime64(args.hour)
    ds = xr.Dataset(
        {"M_r_diff": (("lat", "lon"), diff.astype(np.float32), {
            "long_name": "reflected shortwave exitance, ERA5 (1 deg area-weighted overlap mean) minus CERES SYN1deg-1H",
            "units": "W m-2"})},
        coords={"lat": ("lat", lat_c, {"units": "degrees_north"}),
                "lon": ("lon", lon_c, {"units": "degrees_east"}),
                "time": hour},
        attrs={"hour": f"{args.hour} to {(hour + np.timedelta64(1, 'h')).astype(str)} UTC",
               "era5_file": args.era5.name, "ceres_file": args.ceres.name,
               "area_weighted_mean_W_m-2": float(mean), "area_weighted_rms_W_m-2": float(rms)})
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    out = PLOT_DIR / f"flux_difference_{args.hour.replace('-', '').replace(':', '')}.nc"
    ds.to_netcdf(out)
    print(f"hour {args.hour} UTC: area-weighted mean {mean:+.1f} W/m², RMS {rms:.1f} W/m²")
    print(f"saved {out}")


if __name__ == "__main__":
    main()
