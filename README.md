# ERA5 TOA Radiation Downloader

Downloads hourly top-of-atmosphere (TOA) radiation fields from the ERA5 reanalysis via the [Copernicus Climate Data Store (CDS)](https://cds.climate.copernicus.eu/) and saves them under a descriptive, auto-generated filename.

Default variables:

| CDS variable                    | Short name | Description                          |
|---------------------------------|------------|--------------------------------------|
| `toa_incident_solar_radiation`  | `tisr`     | Incoming solar radiation at TOA      |
| `top_net_solar_radiation`       | `tsr`      | Net shortwave radiation at TOA       |
| `top_net_thermal_radiation`     | `ttr`      | Net longwave (thermal) radiation at TOA |

All three are accumulated fields in J/m² over the preceding hour; divide by 3600 to get W/m².

## Requirements

- Python 3.8+
- [`cdsapi`](https://pypi.org/project/cdsapi/)
- A CDS account

```bash
pip install cdsapi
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

Edit the `request` dictionary in `download_era5.py`, then run:

```bash
python download_era5.py
```

The file is written to `OUT_DIR` (default `../Masterarbeit/ERA5`). The directory is created if it does not exist. Note that `OUT_DIR` is relative to the **current working directory**, not the script location.

### Configuring the request

| Key               | Example                          | Notes                                    |
|-------------------|----------------------------------|------------------------------------------|
| `variable`        | see table above                  | Any ERA5 single-level variable name      |
| `year`            | `["2026"]`                       | List of strings                          |
| `month`           | `["09"]`                         | Zero-padded                              |
| `day`             | `["01"]`                         | Zero-padded                              |
| `time`            | `["00:00", ..., "23:00"]`        | Hourly steps                             |
| `data_format`     | `"netcdf"` or `"grib"`           | Determines file extension                |
| `download_format` | `"unarchived"` or `"zip"`        | `zip` overrides the extension to `.zip`  |

Example: a full month of data:

```python
"month": ["09"],
"day": [f"{d:02d}" for d in range(1, 31)],
```

## Output filename

```
<dataset>_<variables>_<date>_h<hours>.<ext>
```

Each date component and the hour range collapse to `first-last` if multiple values are requested. The default request produces:

```
reanalysis-era5-single-levels_tisr-tsr-ttr_20260901_h00-23.nc
```

Variables without an entry in `SHORT` keep their full CDS name. Add entries there to shorten them.

**Limitation:** ranges only show the minimum and maximum value, so non-contiguous selections (e.g. days `01`, `15`) appear as `01-15`.

## Notes

- Requests are queued on the CDS side; large requests can take from minutes to hours. Progress is visible under *Your requests* on the CDS website.
- ERA5 is published with a delay of roughly 5 days. More recent dates are only available as ERA5T (preliminary) data.
- The CDS limits request size. Split very large requests (e.g. by month) if they are rejected.
