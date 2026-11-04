from pathlib import Path

import cdsapi
import xarray as xr
import sys


OUT_DIR = Path.home() / "Masterarbeit-Data/ERA5"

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
    "year": ["2026"],
    "data_format": "netcdf",
    "download_format": "unarchived",
}

requests = [
    {**base, "month": ["04"], "day": ["30"], "time": ["23:00"]},
    {**base, "month": ["05"], "day": [f"{d:02d}" for d in range(1, 32)], "time": [f"{h:02d}:00" for h in range(24)]},
    {**base, "month": ["06"], "day": ["01"], "time": ["00:00", "01:00"]},
]


def span(values):
    v = sorted(values)
    return v[0] if len(v) == 1 else f"{v[0]}-{v[-1]}"


def make_filename(dataset, req):
    variables = "-".join(SHORT.get(v, v) for v in req["variable"])
    date = "".join(span(req[k]) for k in ("year", "month", "day"))
    hours = span([t[:2] for t in req["time"]])
    ext = "zip" if req.get("download_format") == "zip" else EXT[req["data_format"]]
    return f"{dataset}_{variables}_{date}_h{hours}.{ext}"


def make_merged_filename(dataset, reqs):
    first, last = reqs[0], reqs[-1]
    variables = "-".join(SHORT.get(v, v) for v in first["variable"])
    start = f"{first['year'][0]}{first['month'][0]}{first['day'][0]}h{min(first['time'])[:2]}"
    end = f"{last['year'][-1]}{last['month'][-1]}{last['day'][-1]}h{max(last['time'])[:2]}"
    return f"{dataset}_{variables}_{start}-{end}.{EXT[first['data_format']]}"


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    client = cdsapi.Client()

    # download each request separately
    parts = []
    for req in requests:
        part = OUT_DIR / make_filename(dataset, req)
        client.retrieve(dataset, req).download(str(part))
        print(f"Saved to {part}")
        parts.append(part)

    # merge into one continuous time series
    target = OUT_DIR / make_merged_filename(dataset, requests)
    datasets = [xr.open_dataset(p) for p in parts]
    merged = xr.concat(datasets, dim="valid_time", coords="minimal", compat="override").sortby("valid_time")
    merged.to_netcdf(target, encoding={"valid_time": {"units": "seconds since 1970-01-01",
                                                      "calendar": "proleptic_gregorian",
                                                      "dtype": "int64"}})
    n_fields = merged.sizes["valid_time"]
    for d in datasets:
        d.close()
    print(f"Merged {n_fields} hourly fields to {target}")

    # remove the parts only after the merged file was written successfully
    for p in parts:
        p.unlink()
        print(f"Deleted {p.name}")


if __name__ == "__main__":
    main()