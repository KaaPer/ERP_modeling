# plot_beta_improvement.py

Plots the daily improvement of the hourly ERP inputs (CERES SYN1deg hourly, ERA5 hourly) over the CERES climatology against the beta angle, across all evaluated months. This is the summary figure of the geometry and seasonal dependence.

## Requirements

- Python 3.9+, `numpy`, `matplotlib`
- `compare_erp.py` run for the months (`Plots/<YYYY-MM>/period/acc_daily_stats.csv`)
- beta angle file from `beta_angle.py` covering all months

## Usage

```bash
python plot_beta_improvement.py                       # all months in MONTHS, axis z
python plot_beta_improvement.py --axis x
python plot_beta_improvement.py --months 2026-01 2026-05 2026-07
```

| Argument | Default | Effect |
|---|---|---|
| `--months` | `MONTHS` | months to include (missing ones are skipped with a message) |
| `--axis` | `z` | axis of the accelerometer residual |

## Quantity

Per day and model:

```
Δ = (RMS(ACC − model) − RMS(ACC − CERES-clim)) / RMS(ACC − CERES-clim) · 100 %
```

with the high-pass filtered residuals from `compare_erp.py`. **Negative = the model fits the accelerometer better than the climatology.** Days excluded in `compare_erp.py` (automatic rule, manual list) are not in the statistics files and therefore not in the plot.

The beta angle is linearly interpolated from the beta file to each day.

## Output

`Plots/beta_comparison/`:

| File | Content |
|---|---|
| `improvement_vs_beta_<axis>.png` | Δ against \|β\|, one point per day, coloured by month, linear fit with correlation; one panel per model |
| `improvement_timeseries_<axis>.png` | Δ over time per month, with \|β\| on a second axis; title shows the mean solar declination |
| `improvement_vs_beta_<axis>.csv` | all daily values: month, day, β, \|β\|, declination, RMS of the climatology residual, Δ per model |

Console: per model the correlation with |β|, the linear fit and its zero crossing, and a table of mean Δ per |β| bin and month (number of days in brackets):

```
CERES SYN1deg hourly: r(|beta|) = 0.75, fit -38.4 % +0.52 %/deg (zero crossing at |beta| = 74 deg)
  |beta| bin       2026-01     2026-05     2026-07         all
  0-20                        -27.5 ( 6)               -27.5 ( 6)
  ...
```

Reading the bin table along a row (same |β|, different months) shows the seasonal effect; along a column (same month, different |β|) the geometry effect.

## Configuration

| Constant | Meaning |
|---|---|
| `PLOT_DIR` | root of the `compare_erp.py` output |
| `BETA_FILE` | beta angle CSV, e.g. `beta_angle_2025-09-01_2026-08-31.csv` |
| `MONTHS` | default months |
| `EXCLUDE_DAYS` | additional days to drop (normally empty; exclusions belong in `compare_erp.py`, this is only for quick sensitivity tests) |
| `REFERENCE`, `MODELS` | reference residual and the models compared against it |
| `BINS` | \|β\| bin edges of the summary table [deg] |
