# ERA5 TOA Radiation Downloader

Downloads hourly top-of-atmosphere (TOA) radiation fields from the ERA5 reanalysis via the [Copernicus Climate Data Store (CDS)](https://cds.climate.copernicus.eu/), saves each request under a descriptive, auto-generated filename, and merges all parts into one continuous netCDF time series.

Default variables:

| CDS variable                    | Short name | Description                             |
|---------------------------------|------------|-----------------------------------------|
| `toa_incident_solar_radiation`  | `tisr`     | Incoming solar radiation at TOA         |
| `top_net_solar_radiation`       | `tsr`      | Net shortwave radiation at TOA          |
| `top_net_thermal_radiation`     | `ttr`      | Net longwave (thermal) radiation at TOA |

All three are accumulated fields in J/m² over the **preceding** hour; divide by 3600 to get W/m². `ttr` is a net flux with downward positive, so its values are negative; the outgoing longwave flux is `-ttr/3600`.

## Requirements

- Python 3.8+
- [`cdsapi`](https://pypi.org/project/cdsapi/)
- [`xarray`](https://pypi.org/project/xarray/) with a netCDF backend ([`netCDF4`](https://pypi.org/project/netCDF4/) or `h5netcdf`), needed for merging
- A CDS account

```bash
pip install cdsapi xarray netCDF4
```

or with conda:

```bash
conda install -c conda-forge cdsapi xarray netcdf4
```

## CDS setup

1. Register at <https://cds.climate.copernicus.eu/> and log in.
2. Accept the licence on the [ERA5 single levels dataset page](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels) (*Download data* tab → *Terms of use*). Requests fail until this is done.
3. Copy your personal access token from your CDS profile and create `~/.cdsapirc`:

   ```
   url: https://cds.climate.copernicus.eu/api
   key: <PERSONAL-ACCESS-TOKEN>
   ```

## Usage

Edit the `requests` list in `download_era5.py`, then run:

```bash
python download_era5.py
```

The script

1. downloads each request in `requests` to its own file,
2. merges all parts along `valid_time` into one file, sorted by time.

Files are written to `OUT_DIR` (default `../Masterarbeit/ERA5`, relative to the **script location**). The directory is created if it does not exist. The part files are kept and can be deleted after the merge.

### Configuring the requests

Common settings live in `base`; each entry in `requests` adds the date and hours:

```python
requests = [
    {**base, "month": ["08"], "day": ["30"], "time": ["23:00"]},
    {**base, "month": ["08"], "day": ["31"], "time": [f"{h:02d}:00" for h in range(24)]},
    {**base, "month": ["09"], "day": ["01"], "time": ["00:00", "01:00"]},
]
```

| Key               | Example                          | Notes                                    |
|-------------------|----------------------------------|------------------------------------------|
| `variable`        | see table above                  | Any ERA5 single-level variable name      |
| `year`            | `["2026"]`                       | List of strings                          |
| `month`           | `["09"]`                         | Zero-padded                              |
| `day`             | `["01"]`                         | Zero-padded                              |
| `time`            | `["00:00", ..., "23:00"]`        | Hourly steps                             |
| `data_format`     | `"netcdf"` or `"grib"`           | Determines file extension                |
| `download_format` | `"unarchived"` or `"zip"`        | `zip` overrides the extension to `.zip`  |

The CDS combines `year × month × day × time` as a Cartesian product. A time range that does not start and end on full days (or crosses a month boundary) therefore needs **one request per day**, as in the example above. Combining e.g. `month: ["08", "09"]` with `day: ["30", "31", "01"]` would also fetch Aug 1 and Sep 30.

### Which hours to request

ERA5 tags each accumulation at the **end** of its hour: `valid_time` 01:00 contains 00:00–01:00. To cover the calendar day D completely (00:00–24:00), request `valid_time` D 01:00 to D+1 00:00 (24 fields). Add one or two hours on each side as margin for orbit integration.

The example above (`valid_time` Aug 30 23:00 – Sep 1 01:00, 27 fields) covers Aug 30 22:00 – Sep 1 01:00, i.e. all of Aug 31 plus margin.

The requested hours must be **continuous**. Gaps in the merged time series are rejected later by the conversion to GROOPS.

## Output filenames

Each part:

```
<dataset>_<variables>_<date>_h<hours>.<ext>
```

Each date component and the hour range collapse to `first-last` if multiple values are requested, e.g.

```
reanalysis-era5-single-levels_tisr-tsr-ttr_20260831_h00-23.nc
```

Merged file (first and last requested hour):

```
<dataset>_<variables>_<YYYYMMDD>h<HH>-<YYYYMMDD>h<HH>.<ext>
reanalysis-era5-single-levels_tisr-tsr-ttr_20260830h23-20260901h01.nc
```

The merged file keeps the CDS time encoding (`valid_time` in `seconds since 1970-01-01`), so it can be read directly by GROOPS (`NetCdf2GriddedDataTimeSeries`).

Variables without an entry in `SHORT` keep their full CDS name. Add entries there to shorten them.

**Limitation:** ranges only show the minimum and maximum value, so non-contiguous selections (e.g. days `01`, `15`) appear as `01-15`.

## Notes

- Requests are queued on the CDS side; large requests can take from minutes to hours. Progress is visible under *Your requests* on the CDS website.
- ERA5 is published with a delay of roughly 5 days. More recent dates are only available as ERA5T (preliminary) data.
- The CDS limits request size. Split very large requests (e.g. by month) if they are rejected.
- Merging requires `netCDF4` or `h5netcdf`. Without one of them, xarray fails with `found the following matches with the input file in xarray's IO backends`; the downloaded parts are kept and only the merge has to be repeated.