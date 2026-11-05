# download_era5.py

Downloads hourly ERA5 top-of-atmosphere radiation for whole months from the Copernicus Climate Data Store (CDS) and merges each month into one netCDF file, ready for GROOPS `NetCdf2GriddedDataTimeSeries`.

## Requirements

- Python 3.9+
- `cdsapi`, `xarray`, `netCDF4` (or `h5netcdf`)
- A CDS account with the licence of *ERA5 hourly data on single levels* accepted

```bash
pip install cdsapi xarray netCDF4
```

`~/.cdsapirc`:

```
url: https://cds.climate.copernicus.eu/api
key: <PERSONAL-ACCESS-TOKEN>
```

## Variables

| CDS variable | Short | Content |
|---|---|---|
| `toa_incident_solar_radiation` | `tisr` | incoming solar radiation at TOA |
| `top_net_solar_radiation` | `tsr` | net shortwave radiation at TOA |
| `top_net_thermal_radiation` | `ttr` | net longwave radiation at TOA (downward positive, i.e. negative) |

All three are accumulated over the hour **before** `valid_time`, in J/m². Reflected SW = (tisr − tsr)/3600, emitted LW = −ttr/3600 (W/m²); this conversion is done later by `GriddedDataTimeSeries2Era5Flux`.

## Usage

```bash
python download_era5.py 2026-03 2026-06
python download_era5.py 2025-09 2025-10 2026-08 --parallel 3
```

| Argument | Effect |
|---|---|
| `months` | one or more months as `YYYY-MM` |
| `--parallel N` | number of months processed at the same time (default 1) |

## What is requested

Per month, three requests (the CDS combines year × month × day × time as a Cartesian product, so a range across month boundaries needs separate requests):

| Request | valid_time | Purpose |
|---|---|---|
| 1 | last day of the previous month, 23:00 | one hour margin before the month |
| 2 | all days of the month, 00:00–23:00 | the month |
| 3 | first day of the next month, 00:00 and 01:00 | end of the last hour + one hour margin |

Because accumulations are tagged at the end of the hour, this covers the previous day 22:00 to the next month 01:00, i.e. the complete month with one hour margin on each side. Month lengths and year changes are handled automatically.

## Output

`OUT_DIR` (default `~/Masterarbeit-Data/ERA5`):

```
reanalysis-era5-single-levels_tisr-tsr-ttr_<YYYYMMDD>h<HH>-<YYYYMMDD>h<HH>.nc
e.g. reanalysis-era5-single-levels_tisr-tsr-ttr_20260228h23-20260401h01.nc
```

The time axis is written as `valid_time` in `seconds since 1970-01-01`, as in the original CDS files. The three part files are deleted after a successful merge.

## Behaviour

- **Resumable**: months whose merged file exists are skipped; part files from an interrupted run are reused instead of downloaded again.
- **Error handling**: if one month fails, the others continue; the summary lists the failed months. Rerun with the same arguments.
- **Merge** loads one month into memory (~10–20 GB at 0.25°). With 62 GB RAM, `--parallel 2` or `3` is safe.

## Notes

- Requests are queued at the CDS; waiting times range from minutes to hours. Progress is visible under *Your requests* on the CDS website.
- ERA5 is published with about 5 days delay.
- The merged netCDF is the input for `NetCdf2GriddedDataTimeSeries` (variable names `longitude`, `latitude`, `valid_time`, data `tisr`, `tsr`, `ttr`).
