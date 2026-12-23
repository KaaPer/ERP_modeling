"""Download ERA5 TOA radiation (tisr, tsr, ttr) for whole months, one merged netCDF per month.

For each month the requests cover valid_time (first day) 01:00 ... (first day of next month) 00:00.
ERA5 accumulations are tagged at the end of the hour, so this is exactly the hours of the month.
Parts are merged into one file and deleted afterwards.
Months whose merged file already exists are skipped.

Usage:
    python -m download.download_era5 2026-03 2026-06
    python -m download.download_era5 2026-08 2026-09 2026-10 --parallel 2
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date, timedelta

import cdsapi
import xarray as xr

from common import config

OUT_DIR = config.ERA5_DIR              # from config.json

SHORT = {
    "toa_incident_solar_radiation": "tisr",
    "top_net_solar_radiation": "tsr",
    "top_net_thermal_radiation": "ttr",
}
EXT = {"netcdf": "nc", "grib": "grib"}

dataset = "reanalysis-era5-single-levels"
base = {
    "product_type": ["reanalysis"],
    "variable": [
        "toa_incident_solar_radiation",
        "top_net_solar_radiation",
        "top_net_thermal_radiation",
    ],
    "data_format": "netcdf",
    "download_format": "unarchived",
}


def month_requests(month):
    """Requests for one month 'YYYY-MM': first day 01:00-23:00, remaining days all hours, next day 00:00."""
    first = date.fromisoformat(month + "-01")
    nxt = (first + timedelta(days=32)).replace(day=1)
    last = nxt - timedelta(days=1)

    def req(d, days, times):
        return {**base, "year": [f"{d.year}"], "month": [f"{d.month:02d}"], "day": days, "time": times}

    return [
        req(first, ["01"], [f"{h:02d}:00" for h in range(1, 24)]),
        req(first, [f"{d:02d}" for d in range(2, last.day + 1)], [f"{h:02d}:00" for h in range(24)]),
        req(nxt, ["01"], ["00:00"]),
    ]


def span(values):
    v = sorted(values)
    return v[0] if len(v) == 1 else f"{v[0]}-{v[-1]}"


def make_filename(dataset, req):
    variables = "-".join(SHORT.get(v, v) for v in req["variable"])
    date_str = "".join(span(req[k]) for k in ("year", "month", "day"))
    hours = span([t[:2] for t in req["time"]])
    ext = "zip" if req.get("download_format") == "zip" else EXT[req["data_format"]]
    return f"{dataset}_{variables}_{date_str}_h{hours}.{ext}"


def make_merged_filename(dataset, reqs):
    first, last = reqs[0], reqs[-1]
    variables = "-".join(SHORT.get(v, v) for v in first["variable"])
    start = f"{first['year'][0]}{first['month'][0]}{first['day'][0]}h{min(first['time'])[:2]}"
    end = f"{last['year'][-1]}{last['month'][-1]}{last['day'][-1]}h{max(last['time'])[:2]}"
    return f"{dataset}_{variables}_{start}-{end}.{EXT[first['data_format']]}"


def download_month(month):
    requests = month_requests(month)
    target = OUT_DIR / make_merged_filename(dataset, requests)
    if target.exists():
        return f"{month}: {target.name} exists, skipped"

    client = cdsapi.Client()
    parts = []
    for req in requests:
        part = OUT_DIR / make_filename(dataset, req)
        if not part.exists():           # parts from an interrupted run are reused
            client.retrieve(dataset, req).download(str(part))
        print(f"{month}: saved {part.name}")
        parts.append(part)

    # merge into one continuous time series
    datasets = [xr.open_dataset(p) for p in parts]
    merged = xr.concat(datasets, dim="valid_time", coords="minimal", compat="override").sortby("valid_time")
    # one time step per chunk (compressed): GROOPS reads epoch by epoch; the CDS chunks span 120 time
    # steps and would be decompressed again for every epoch. Lossless, the values are unchanged.
    encoding = {v: {"chunksizes": tuple(1 if d == "valid_time" else merged.sizes[d] for d in merged[v].dims),
                    "zlib": True, "complevel": 1, "shuffle": True}
                for v in merged.data_vars}
    encoding["valid_time"] = {"units": "seconds since 1970-01-01", "calendar": "proleptic_gregorian",
                              "dtype": "int64"}
    merged.to_netcdf(target, encoding=encoding)
    n_fields = merged.sizes["valid_time"]
    for d in datasets:
        d.close()

    # remove the parts only after the merged file was written successfully
    for p in parts:
        p.unlink()
    return f"{month}: merged {n_fields} hourly fields to {target.name}, parts deleted"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("months", nargs="+", help="months as YYYY-MM")
    parser.add_argument("--parallel", type=int, default=1,
                        help="months processed at the same time (each merge needs ~10-20 GB RAM)")
    args = parser.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    failed = []
    with ThreadPoolExecutor(max_workers=args.parallel) as pool:
        futures = {pool.submit(download_month, m): m for m in args.months}
        for f in as_completed(futures):
            try:
                print(f.result())
            except Exception as e:  # keep the other months running
                failed.append(futures[f])
                print(f"{futures[f]}: FAILED: {e}")
    if failed:
        print(f"\nfailed: {', '.join(failed)} -- rerun to retry (downloaded parts are reused)")


if __name__ == "__main__":
    main()
