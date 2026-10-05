from pathlib import Path

import cdsapi

OUT_DIR = Path("../Masterarbeit/ERA5")

SHORT = {
    "toa_incident_solar_radiation": "tisr",
    "top_net_solar_radiation": "tsr",
    "top_net_thermal_radiation": "ttr",
}
EXT = {"netcdf": "nc", "grib": "grib"}

dataset = "reanalysis-era5-single-levels"
request = {
    "product_type": ["reanalysis"],
    "variable": [
        "toa_incident_solar_radiation",
        "top_net_solar_radiation",
        "top_net_thermal_radiation",
    ],
    "year": ["2026"],
    "month": ["09"],
    "day": ["01"],
    "time": [f"{h:02d}:00" for h in range(24)],
    "data_format": "netcdf",
    "download_format": "unarchived",
}


def span(values):
    v = sorted(values)
    return v[0] if len(v) == 1 else f"{v[0]}-{v[-1]}"


def make_filename(dataset, req):
    variables = "-".join(SHORT.get(v, v) for v in req["variable"])
    date = "".join(span(req[k]) for k in ("year", "month", "day"))
    hours = span([t[:2] for t in req["time"]])
    ext = "zip" if req.get("download_format") == "zip" else EXT[req["data_format"]]
    return f"{dataset}_{variables}_{date}_h{hours}.{ext}"


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    target = OUT_DIR / make_filename(dataset, request)

    client = cdsapi.Client()
    client.retrieve(dataset, request).download(str(target))
    print(f"Saved to {target}")


if __name__ == "__main__":
    main()