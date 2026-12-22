"""Convert CERES SYN1deg-1H TOA fluxes into GROOPS GriddedDataTimeSeries files.

Writes two files (reflected SW, emitted LW) in W/m² that can be used directly in
radiationPressure (inputfileShortwaveFluxTimeSeries / inputfileLongwaveFluxTimeSeries).
Same format as the ERA5 files from GriddedDataTimeSeries2Era5Flux:
  - 1 deg cell-centered grid, north->south, -179.5...179.5 deg, 30 km ellipsoidal height
  - unit-sphere cell areas
  - spline degree 0: one value per hour, epochs are the interval boundaries
CERES tags each hourly mean at the middle of the hour -> boundaries = time +- 30 min.

Output is GROOPS text format (.txt). Convert to binary for speed with FileConvert (.txt -> .dat).
"""
import sys
from pathlib import Path

from tqdm import tqdm

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))   # config.py in the repository root
import config  # noqa: E402

IN_DIR = config.CERES_DIR              # from config.json
OUT_DIR = config.DATA_DIR

# one or several monthly CERES files, concatenated in time
INPUT_FILES = [
    "CERES_SYN1deg-1H_Terra-Aqua-NOAA20_Ed4.2_Subset_20260501-20260531.nc",
]
if len(sys.argv) > 1:          # file names from the command line replace the list above
    INPUT_FILES = sys.argv[1:]
VARIABLES = {"sw": "toa_sw_all_1h", "lw": "toa_lw_all_1h"}

HEIGHT = 30000.0                                  # [m], same as GROOPS CERES files and ERA5 conversion
ELLIPSOID_A, ELLIPSOID_B = 6378137.0, 6356752.314140356  # WGS84, as in the ERA5 files
MJD_CERES_EPOCH = 51604.0                         # 2000-03-01 00:00 ("days since 2000-03-01")


def mjd_to_str(mjd):
    t = np.datetime64("1858-11-17") + np.timedelta64(int(round(mjd * 86400)), "s")
    return str(t).replace("T", "_").replace(":", "-")


def main():
    parts = [xr.open_dataset(IN_DIR / f, decode_times=False) for f in INPUT_FILES]
    ds = xr.concat(parts, dim="time").sortby("time") if len(parts) > 1 else parts[0]

    # time: CERES middle of hour -> interval boundaries (MJD)
    # (CERES stores time as float32: snap to exact half hours in float64 before anything else)
    half_hours = np.round(ds["time"].values.astype(np.float64) * 48).astype(np.int64)
    if np.any(np.diff(half_hours) != 2):
        bad = np.where(np.diff(half_hours) != 2)[0][0]
        raise ValueError(f"time series is not continuous hourly after node {bad}")
    mid = MJD_CERES_EPOCH + half_hours / 48
    epochs = np.append(mid - 1 / 48, mid[-1] + 1 / 48)

    # grid: north -> south, -180 -> 180 (CERES lon 0.5..359.5 is shifted)
    ds = ds.assign_coords(lon=((ds["lon"] + 180) % 360) - 180).sortby("lon").sortby("lat", ascending=False)
    lon, lat = ds["lon"].values, ds["lat"].values
    res = abs(lat[1] - lat[0])
    lon_g, lat_g = np.meshgrid(lon, lat)            # rows = latitude, columns = longitude
    area_row = np.deg2rad(res) * (np.sin(np.deg2rad(lat + res / 2)) - np.sin(np.deg2rad(lat - res / 2)))
    area_g = np.repeat(area_row[:, None], len(lon), axis=1)
    n_points = lon_g.size

    t0, t1 = mjd_to_str(epochs[0])[:13], mjd_to_str(epochs[-1])[:13]
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    for key, var in VARIABLES.items():
        data = ds[var].values.astype(float)          # (time, lat, lon)
        data[(data < 0) | ~np.isfinite(data)] = np.nan
        n_missing = int(np.isnan(data).sum())
        data = np.nan_to_num(data, nan=0.0)          # model cannot handle NaN

        target = OUT_DIR / f"ceres-syn1deg-1h_{key}_{t0.replace('-', '').replace('_', 'h')}-{t1.replace('-', '').replace('_', 'h')}.txt"
        with open(target, "w") as f:
            f.write("groops griddedDataTimeSeries version=20200123\n")
            f.write(f"{0:11d}{len(epochs):11d}{1:11d} 1 {0:10d}  {ELLIPSOID_A:.18e}  {ELLIPSOID_B:.18e} {n_points:10d}\n")
            f.write("# longitude [deg]           latitude [deg]            height [m]                unit areas [-]\n")
            f.write("# " + "=" * 103 + "\n")
            np.savetxt(f, np.column_stack([lon_g.ravel(), lat_g.ravel(), np.full(n_points, HEIGHT), area_g.ravel()]),
                       fmt="%26.18e")
            f.write("# times\n# =====\n")
            np.savetxt(f, epochs, fmt="%25.18f")
            for k in tqdm(range(data.shape[0]), desc=f"writing {key}", unit="h"):
                f.write(f"# {mjd_to_str(epochs[k])}\n# data0\n# {'=' * 24}\n")
                np.savetxt(f, data[k].ravel(), fmt="%26.18e")
        print(f"{key}: {data.shape[0]} nodes, {len(epochs)} epochs, {n_points} points"
              f"{f', {n_missing} missing values set to 0' if n_missing else ''}")
        print(f"  global mean {np.average(data.mean(axis=0), weights=area_g):.2f} W/m² (area-weighted)")
        print(f"  saved {target}")

    for p in parts:
        p.close()
    print(f"covers {mjd_to_str(epochs[0])} ... {mjd_to_str(epochs[-1])}")


if __name__ == "__main__":
    main()
