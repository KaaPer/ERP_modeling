# beta_improvement.py

Plots the daily improvement of the hourly ERP inputs (CERES SYN1deg hourly, ERA5 hourly) over the CERES climatology against the beta angle, across all evaluated months. This is the summary figure of the geometry and seasonal dependence.

## Requirements

- Python 3.9+, `numpy`, `matplotlib`
- `compare_erp.py --all` (`Plots/all/period/acc_daily_stats.csv`)
- beta angle file from `beta_angle.py` covering all months

## Usage

```bash
python beta_improvement.py                       # all months in MONTHS, axis z
python beta_improvement.py --axis x
python beta_improvement.py --months 2026-01 2026-05 2026-07
```

| Argument | Default | Effect |
|---|---|---|
| `--months` | `MONTHS` | months to include (selected from the full run; months without data contribute no days) |
| `--axis` | `z` | axis of the accelerometer residual |

## Quantity

Per day and model:

```
Δ = (RMS(ACC − model) − RMS(ACC − CERES-clim)) / RMS(ACC − CERES-clim) · 100 %
```

with the high-pass filtered residuals from `compare_erp.py --all`. **Negative = the model fits the accelerometer better than the climatology.** Days excluded in `compare_erp.py` (automatic rule, manual list) are not in the statistics files and therefore not in the plot.

The beta angle is linearly interpolated from the beta file to each day.

The daily values are taken from the full run, not from the monthly runs (`Plots/<YYYY-MM>/`). In the full run, every day is filtered together with its adjacent days, also across month boundaries. In a monthly run, the first and last day of the month lack the neighbour in the adjacent month, so the edge effect of the high-pass falls inside these days.

## Output

`Plots/beta_comparison/`:

| File | Content |
|---|---|
| `improvement_vs_beta_<axis>.png` | Δ against \|β\|, one point per day, coloured by calendar month (cyclic colormap: similar seasons, similar colors), mean per \|β\| bin with standard error, plateau-and-breakdown fit; one panel per model |
| `improvement_timeseries_<axis>.png` | Δ over time per month, with \|β\| on a second axis; title shows the mean solar declination |
| `improvement_vs_beta_<axis>.csv` | all daily values: month, day, β, \|β\|, declination, RMS of the climatology residual, Δ per model |

Console, per model:

- mean change, number of days better than the climatology, correlation with |β|
- **linear model** in |β| (for reference)
- **plateau + breakdown**: Δ = plateau + slope · max(0, |β| − knee); the knee is found by grid search (20…75°, 0.5° steps). Reports plateau, slope, knee and the zero crossing (|β| where hourly data stops being better).
- **plateau + breakdown + declination**: the same with the solar declination as an additional term, quantifying the seasonal effect (also given as the difference summer +23° vs. winter −23°)
- table of mean Δ per |β| bin and month (number of days in brackets)

```
CERES SYN1deg hourly: 327 days, mean -16.7 %, better than climatology on 299/327 days, r(|beta|) = 0.61
  linear in |beta|: R² = 0.37, residual RMS 9.3 %, -30.4 % +0.326 %/deg
  plateau + breakdown: R² = 0.70, residual RMS 6.4 %
    plateau        -22.98 ± 0.42 %  (for |beta| < 54.5 deg)
    breakdown      +1.674 ± 0.061 %/deg above 54.5 deg
    zero crossing at |beta| = 68 deg
  plateau + breakdown + declination: R² = 0.80, residual RMS 5.3 %
    ...
    declination    -0.217 ± 0.017 %/deg  (t = -12.5), summer (+23 deg) vs. winter (-23 deg): -10.0 percentage points
```

Reading the bin table along a row (same |β|, different months) shows the seasonal effect; along a column (same month, different |β|) the geometry effect.

## Configuration

| Constant | Meaning |
|---|---|
| `PLOT_DIR` | root of the `compare_erp.py` output |
| `ALL_DAILY` | daily statistics of the full run, `PLOT_DIR/all/period/acc_daily_stats.csv` |
| `BETA_FILE` | beta angle CSV, e.g. `beta_angle_2025-09-01_2026-08-31.csv` |
| `MONTHS` | default months |
| `EXCLUDE_DAYS` | additional days to drop (normally empty; exclusions belong in `compare_erp.py`, this is only for quick sensitivity tests) |
| `REFERENCE`, `MODELS` | reference residual and the models compared against it |
| `BINS` | \|β\| bin edges of the summary table and the binned means in the plot [deg] |
