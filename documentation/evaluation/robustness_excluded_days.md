# robustness_excluded_days.py

Robustness check of the automatic day exclusion in `compare_erp.py`. The script recomputes the daily statistics of the accelerometer comparison (`acc`) for the excluded days only and evaluates the radial results with and without these days.

## Purpose

`compare_erp.py` excludes days on which the daily RMS of the residual ACC − CERES-clim exceeds 2× (x) or 1.5× (z) the median of its calendar month. These days are removed from all accelerometer results. This script shows how much the results depend on that choice, without rerunning the full period.

## Usage

Run in the folder of `compare_erp.py`, after `python -m evaluation.compare_erp --all`:

```bash
python -m evaluation.robustness_excluded_days
```

There are no command-line options. Paths, control days and tolerance are set at the top of the script:

| Constant | Default | Meaning |
|---|---|---|
| `RUN_DIR` | `<output_dir>/all/period` | output of `python -m evaluation.compare_erp --all` (read only) |
| `OUT_DIR` | `<output_dir>/robustness` | output folder |
| `CONTROL_DAYS` | `2026-04-17`, `2026-01-15` | retained days used to check the recomputation |
| `TOL` | `1e-6` | maximum relative deviation of the control days |

## Input

- `DATA_DIR` from `compare_erp.py`: simulations and synchronized accelerometer per day (read only)
- `<output_dir>/all/period/acc_excluded_days.csv`: the days to recompute
- `<output_dir>/all/period/acc_daily_stats.csv`: daily statistics of the retained days

## Method

1. `compare_erp.py` is imported, not modified. Configuration (`COMPARISONS["acc"]`, `FILES`, `DATA_DIR`, `OUT_DIR`) and functions (`find_days`, `available_days`, `load_and_align`, `run_comparison`) are used as they are.
2. Only the `acc` comparison is computed, without plots.
3. Each day is loaded together with its available neighboring days at most one day away, filtered with the 6 h high-pass, and evaluated on its own epochs. This is the same filter window as in `python -m evaluation.compare_erp --all`, where the daily statistics are computed before the exclusion rule is applied.
4. The control days are recomputed the same way and compared with `acc_daily_stats.csv`. If the largest relative deviation of `rms_diff` exceeds `TOL`, the script stops and writes nothing.
5. The statistics of the excluded days are written to the output file and combined with the existing daily statistics for the evaluation.

## Output

`<output_dir>/robustness/acc_daily_stats_excluded.csv`: one row per excluded day, difference and axis, same columns as `acc_daily_stats.csv` (values in m/s²). The script does not overwrite an existing file; delete or rename it to rerun.

Console output, for 327 days (excluded days left out) and 341 days (excluded days included), radial axis:

- yearly RMS in nm/s² and its change relative to the climatology in %
- mean daily change relative to the climatology in %
- number of days on which each input gives the smallest residual
- number of days on which each input is better than the climatology
- mean daily change in January

## Notes

- The yearly RMS is computed from the daily values as the square root of the mean of the squared daily RMS. It is not the RMS of the concatenated series from `period/acc_stats.csv`; for the 327 days the two differ by at most 0.003 nm/s².
- Days without all `acc` input files are skipped in the full run as well; if an excluded or control day is not available, the script stops.
- Runtime: 16 days, each loaded with up to two neighboring days.
