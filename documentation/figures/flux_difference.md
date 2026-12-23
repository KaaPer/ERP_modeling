# flux_difference.py

Computes the difference of the reflected shortwave exitance ERA5 − CERES SYN1deg-1H for one hour on the 1° CERES grid and saves it as netCDF, for a thesis figure.

## Requirements

- Python 3.9+, `numpy`, `xarray`, `netCDF4`

## Input

| Input | Content |
|---|---|
| ERA5 netCDF | merged monthly file from `download_era5.py` with `tisr`, `tsr` and `valid_time` (0.25° grid) |
| CERES netCDF | CERES SYN1deg-1H file with `toa_sw_all_1h`, time in days since 2000-03-01 (1° grid) |

## Usage

```bash
python -m figures.flux_difference                                   # 2026-01-15 11:00-12:00 UTC, January files
python -m figures.flux_difference --hour 2026-04-17T12:00 --era5 <ERA5 netCDF> --ceres <CERES netCDF>
```

| Argument | Default | Effect |
|---|---|---|
| `--hour` | `2026-01-15T11:00` | start of the hour, `YYYY-MM-DDTHH:MM` (UTC) |
| `--era5` | `data_dir/ERA5/reanalysis-era5-single-levels_tisr-tsr-ttr_20260101h01-20260201h00.nc` | ERA5 file containing the hour |
| `--ceres` | `data_dir/CERES/CERES_SYN1deg-1H_Terra-Aqua-NOAA20_Ed4.2_Subset_20260101-20260131.nc` | CERES file containing the hour |

## Processing

1. **ERA5.** ERA5 accumulations are valid for the hour ending at `valid_time`, so the field at start + 1 h is selected. Reflected exitance M_r = (tisr − tsr) / 3600 s in W/m². Longitudes are shifted to −180°…180°.
2. **CERES.** CERES hourly means are time-tagged at the middle of the hour, so the time step closest to start + 30 min is selected. `toa_sw_all_1h` is used directly; negative fill values become NaN. Longitudes are shifted to −180°…180°, latitudes sorted south to north.
3. **Regridding.** As in the GROOPS program `GriddedDataTimeSeries2Era5Flux`, so the ERA5 field is the one used by the ERP model: each 0.25° ERA5 point is treated as a 0.25° cell (bounds clipped at the poles) and weighted by its overlap area with each 1° cell on the unit sphere, Δλ · (sin φ_top − sin φ_bottom). Points on a cell boundary contribute half to each neighbouring cell; longitudes wrap at ±180°.
4. **Difference and statistics.** Difference ERA5 − CERES per cell; area-weighted (cos latitude) mean and RMS over all valid cells.

## Output

`PLOT_DIR` (`output_dir` in `config.json`):

| File | Content |
|---|---|
| `flux_difference_<YYYYMMDD>T<HHMM>.nc` | `M_r_diff(lat, lon)` in W/m², lat −89.5…89.5, lon −179.5…179.5; attributes: hour, input file names, area-weighted mean and RMS |

Console:

```
hour 2026-01-15T11:00 UTC: area-weighted mean <mean> W/m², RMS <rms> W/m²
saved .../flux_difference_20260115T1100.nc
```
