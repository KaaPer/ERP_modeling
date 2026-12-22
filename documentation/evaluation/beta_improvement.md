# beta_improvement.py

Plots the daily improvement of the hourly ERP inputs (CERES SYN1deg hourly, ERA5 hourly) over the CERES climatology against the beta angle, across all evaluated months. This is the summary figure of the geometry and seasonal dependence.

## Requirements

- Python 3.9+, `numpy`, `matplotlib`
- `python -m evaluation.compare_erp --all` (`<output_dir>/all/period/acc_daily_stats.csv`)
- `python -m evaluation.argument_of_latitude --geometry` (`<output_dir>/all/period/daily_geometry.csv`) covering all months

## Usage

```bash
python -m evaluation.beta_improvement                       # all months in MONTHS, axis z
python -m evaluation.beta_improvement --axis x
python -m evaluation.beta_improvement --months 2026-01 2026-05 2026-07
```

| Argument | Default | Effect |
|---|---|---|
| `--months` | `MONTHS` | months to include (selected from the full run; months without data contribute no days) |
| `--axis` | `z` | axis of the accelerometer residual |
| `--timeseries-months` | `TIMESERIES_MONTHS` | months shown in `improvement_timeseries_<axis>.png` (months without data are skipped) |

## Quantity

Per day and model:

```
Δ = (RMS(ACC − model) − RMS(ACC − CERES-clim)) / RMS(ACC − CERES-clim) · 100 %
```

with the high-pass filtered residuals from `python -m evaluation.compare_erp --all`. **Negative = the model fits the accelerometer better than the climatology.** Days excluded in `compare_erp.py` (automatic rule, manual list) are not in the statistics files and therefore not in the plot.

β, solar declination and the eclipse flag of each day are read from `daily_geometry.csv` (β = arcsin of the daily mean of n · s over all orbit epochs), the single source of the daily β for all scripts. Days without a row in the geometry file are skipped and listed on the console.

The daily values are taken from the full run, not from the monthly runs (`<output_dir>/<YYYY-MM>/`). In the full run, every day is filtered together with its adjacent days, also across month boundaries. In a monthly run, the first and last day of the month lack the neighbour in the adjacent month, so the edge effect of the high-pass falls inside these days.

## Classes and seasons

| | Definition |
|---|---|
| classes | 10° bins of \|β\| below 60° (`BINS`); above, the days are split by the eclipse flag into eclipsed (`>=60 eclipsed`) and eclipse-free days |
| seasons (boreal) | winter: declination < −10°, equinox: \|declination\| ≤ 10°, summer: declination > 10° (`SEASON_DECL`) |

The eclipse threshold arcsin(R/r) is 68.8–69.1° over Sep 2025 – Aug 2026, so a fixed |β| edge does not separate eclipsed and eclipse-free days.

## Output

`<output_dir>/beta_comparison/`:

| File | Content |
|---|---|
| `improvement_vs_beta_<axis>.png` | Δ against \|β\|, one point per day in the colour of the model (`common/plot_style.py`), mean per class with standard error (plotted at the mean \|β\| of the class, classes with at least 3 days), plateau-and-breakdown fit; one panel per model, fit parameters (plateau, breakpoint, zero crossing, R²) in the panel title; legend below the panels |
| `improvement_timeseries_<axis>.png` | Δ over time for the months in `--timeseries-months`, one panel per month, in the model colours, with \|β\| on a second axis; title shows the mean solar declination; legend below the panels |
| `improvement_vs_beta_<axis>.csv` | all daily values: month, day, β, \|β\|, declination, eclipse flag, RMS of the climatology residual, Δ per model |

Console, per model:

- mean change, number of days better than the climatology, correlation with |β|
- **linear model** in |β| (for reference)
- **plateau + breakdown**: Δ = plateau + slope · max(0, |β| − knee); the knee is found by grid search (20…75°, 0.5° steps, only knees with at least 3 days above them). Reports plateau, slope, knee and the zero crossing (|β| where hourly data stops being better).
- **plateau + breakdown + declination**: the same with the solar declination as an additional term, quantifying the seasonal effect (also given as the difference summer +23° vs. winter −23°)
- table of mean Δ per class and month (number of days in brackets)
- table of mean Δ per class and season (number of days in brackets), the basis of Table `beta_season`

```
CERES SYN1deg hourly: 327 days, mean -16.7 %, better than climatology on 300/327 days, r(|beta|) = 0.61
  linear in |beta|: R² = 0.37, residual RMS 9.3 %, -30.4 % +0.327 %/deg
  plateau + breakdown: R² = 0.71, residual RMS 6.3 %
    plateau        -22.98 ± 0.42 %  (for |beta| < 54.5 deg)
    breakdown      +1.686 ± 0.060 %/deg above 54.5 deg
    zero crossing at |beta| = 68.1 deg
  plateau + breakdown + declination: R² = 0.80, residual RMS 5.2 %
    ...
    declination    -0.218 ± 0.017 %/deg  (t = -12.8), summer (+23 deg) vs. winter (-23 deg): -10.0 percentage points
```

Reading the class-by-month table along a row (same |β|, different months) shows the seasonal effect; along a column (same month, different |β|) the geometry effect. The class-by-season table gives the same at the level of seasons.

## Configuration

| Constant | Meaning |
|---|---|
| `PLOT_DIR` | root of the `compare_erp.py` output, `output_dir` from `config.json` |
| `ALL_DAILY` | daily statistics of the full run, `PLOT_DIR/all/period/acc_daily_stats.csv` |
| `GEOMETRY_CSV` | daily geometry, `PLOT_DIR/all/period/daily_geometry.csv` (from `python -m evaluation.argument_of_latitude --geometry`) |
| `MONTHS` | default months |
| `TIMESERIES_MONTHS` | default months of the time-series figure (2025-09, 2026-01, 2026-04, 2026-07) |
| `EXCLUDE_DAYS` | additional days to drop (normally empty; exclusions belong in `compare_erp.py`, this is only for quick sensitivity tests) |
| `REFERENCE`, `MODELS` | reference residual and the models compared against it |
| `BINS` | \|β\| bin edges below 60° [deg]; above `BINS[-1]`, eclipsed and eclipse-free days |
| `SEASON_DECL` | \|declination\| limit of the equinox season [deg], 10 |
