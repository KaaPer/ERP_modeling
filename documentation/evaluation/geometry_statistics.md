# geometry_statistics.py

Collects the beta-angle numbers quoted in the thesis that are not produced by `beta_improvement.py` or `scale_factor.py`: the |β| range and eclipse threshold of the period, the correlation of the daily ERP differences with |β|, the monthly mean |β| and solar declination, and the geometry of the example days. All values come from the daily geometry file, so they use the same daily β as every other script.

## Requirements

- Python 3.9+, `numpy`, `pandas`
- `compare_erp.py` and `argument_of_latitude.py` in the package `evaluation` (paths, unit, `GEOMETRY_CSV`, `R_EARTH`)
- `python -m evaluation.compare_erp --all` (`erp_daily_stats.csv`, `acc_daily_stats.csv`)
- `python -m evaluation.argument_of_latitude --geometry` (`daily_geometry.csv`)

## Usage

```bash
python -m evaluation.geometry_statistics
python -m evaluation.geometry_statistics --axis x
python -m evaluation.geometry_statistics --days 2026-01-15 2026-04-17
```

| Argument | Default | Effect |
|---|---|---|
| `--axis {x,y,z}` | `z` | axis of the ERP-only differences |
| `--days` | `EXAMPLE_DAYS` | example days whose geometry is printed |

## Input

All in `OUT_DIR/all/period/`:

| File | From | Used |
|---|---|---|
| `daily_geometry.csv` | `python -m evaluation.argument_of_latitude --geometry` | β, \|β\|, declination, mean orbit radius, eclipse flag per day |
| `erp_daily_stats.csv` | `python -m evaluation.compare_erp --all` | daily RMS of the ERP-only differences (all days, no exclusion) |
| `acc_daily_stats.csv` | `python -m evaluation.compare_erp --all` | list of the evaluated accelerometer days (excluded days are not in the file) |

## Output

Console, also written to `OUT_DIR/all/period/geometry_statistics.txt`:

| Block | Content | Used in the thesis |
|---|---|---|
| period | number of days, \|β\| range (all and evaluated days), eclipse threshold arcsin(R/r) from the daily mean orbit radius, eclipse-free date ranges and their number | Methods (study period), Section 5.3 (eclipse threshold, eclipse-free days) |
| correlation | Pearson r of \|β\| and declination over the evaluated days | Methods (separation of geometry and season) |
| ERP | Pearson r of the daily RMS of each ERP-only difference with \|β\| | Section 5.1 |
| monthly, ERP-only | days, mean \|β\| and mean RMS per difference over all days of the month | Section 5.1 (monthly RMS and the \|β\| at which they occur) |
| monthly, accelerometer | evaluated days, mean \|β\|, mean declination; maximum \|β\| and eclipse-free days over all days of the month | Table `residuals_month`, Section 5.3 (January maximum, July peak) |
| example days | β, \|β\|, declination, eclipse flag, whether the day is evaluated | captions and text of the example-day figures |

`OUT_DIR/all/period/geometry_monthly.csv` holds the monthly table: `month`, `max_abs_beta`, `eclipse_free_days`, `erp_days`, `erp_abs_beta`, one column `rms <difference>` per ERP-only difference (nm/s²), `acc_days`, `acc_abs_beta`, `acc_declination`.

## Notes

- **Two monthly means of |β|.** The ERP-only comparison uses all days with simulations, the accelerometer comparison only the evaluated days. The monthly mean |β| can therefore differ between Section 5.1 and Table `residuals_month` (e.g. September: 61.2° vs. 62.4°). Quote the mean that belongs to the statistic next to it.
- **Eclipse threshold.** arcsin(R/r) with `R_EARTH` (equatorial radius, as for the shadow in `argument_of_latitude.py`) and the daily mean orbit radius; the range reflects the orbit decay over the year.
- **Missing days.** Evaluated days without a row in `daily_geometry.csv` are listed in the first line. ERP days without geometry are left out of the ERP statistics.

## Configuration

| Constant | Meaning |
|---|---|
| `PERIOD_DIR` | `OUT_DIR/all/period`, input and output directory |
| `ERP_DAILY`, `ACC_DAILY` | daily statistics of the full run of `compare_erp.py` |
| `EXAMPLE_DAYS` | default example days, 2026-01-15 and 2026-04-17 |
