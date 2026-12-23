# download_era5.py

Downloads hourly ERA5 top-of-atmosphere radiation for whole months from the Copernicus Climate Data Store (CDS) and merges each month into one netCDF file, ready for GROOPS `NetCdf2GriddedDataTimeSeries`.

## Requirements

- Python 3.9+
- `cdsapi`, `xarray`, `netCDF4` (or `h5netcdf`)
- A CDS account with the licence of *ERA5 hourly data on single levels* accepted

```bash
pip install cdsapi xarray netCDF4
```

`~/.cdsapirc` (Windows: `%USERPROFILE%\.cdsapirc`), with the personal access token from the CDS user profile:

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
python -m download.download_era5 2026-03 2026-06
python -m download.download_era5 2025-09 2025-10 2026-08 --parallel 3
```

| Argument | Effect |
|---|---|
| `months` | one or more months as `YYYY-MM` |
| `--parallel N` | number of months processed at the same time (default 1) |

## What is requested

Per month, three requests (the CDS combines year × month × day × time as a Cartesian product, so the first day and the following day need separate requests):

| Request | valid_time | Covers |
|---|---|---|
| 1 | first day of the month, 01:00–23:00 | 00:00–23:00 of the first day |
| 2 | remaining days of the month, 00:00–23:00 | 23:00 of the first day to 23:00 of the last day |
| 3 | first day of the next month, 00:00 | last hour of the month |

Because accumulations are tagged at the end of the hour, this covers exactly the month, from 00:00 on the first day to 00:00 on the first day of the next month. Month lengths, leap years and year changes are handled automatically.

## Output

`OUT_DIR` (`data_dir/ERA5`, see `config.json`):

```
reanalysis-era5-single-levels_tisr-tsr-ttr_<YYYYMMDD>h<HH>-<YYYYMMDD>h<HH>.nc
e.g. reanalysis-era5-single-levels_tisr-tsr-ttr_20260301h01-20260401h00.nc
```

The time axis is written as `valid_time` in `seconds since 1970-01-01`, as in the original CDS files. The three part files are deleted after a successful merge.

The variables are stored with one time step per chunk (`1 × 721 × 1440`, deflate level 1 with shuffle). The CDS files use chunks of 120 time steps; `NetCdf2GriddedDataTimeSeries` reads epoch by epoch and would decompress each of those chunks again for every epoch, which slows down the import. The re-chunking is lossless. Files merged with an earlier version of the script can be re-chunked without downloading again:

```bash
nccopy -c valid_time/1,latitude/721,longitude/1440 -d1 -s <file>.nc <file>_rechunked.nc && mv <file>_rechunked.nc <file>.nc
```

## Behaviour

- **Resumable**: months whose merged file exists are skipped; part files from an interrupted run are reused instead of downloaded again.
- **Error handling**: if one month fails, the others continue; the summary lists the failed months. Rerun with the same arguments.
- **Merge** loads one month into memory (~10–20 GB at 0.25°). With 62 GB RAM, `--parallel 2` or `3` is safe.

## Notes

- Requests are queued at the CDS; waiting times range from minutes to hours. Progress is visible under *Your requests* on the CDS website.
- ERA5 is published with about 5 days delay.
- The merged netCDF is the input for `NetCdf2GriddedDataTimeSeries` (variable names `longitude`, `latitude`, `valid_time`, data `tisr`, `tsr`, `ttr`).
