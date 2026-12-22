# run_all.py

Runs the complete evaluation and all figures in the order of the README, as a reproduction of all results or as a test after changes to the scripts.

## Requirements

- Python 3.9+ and the requirements of all scripts
- `config.json` with `data_dir` and `output_dir`
- day directories `<data_dir>/<YYYY-MM-DD>/` with the GROOPS simulations and the synchronized accelerometer
- orbit files in `data_dir/Orbit`, the ERA5 and CERES netCDF files of January 2026 for `flux_difference.py`
- for the step `robustness`: no `<output_dir>/robustness/acc_daily_stats_excluded.csv` (the script does not overwrite it). For a complete rerun, use an empty `output_dir`.

## Usage

```bash
python run_all.py                            # everything
python run_all.py --list                     # show the steps and their commands
python run_all.py --from beta_improvement    # resume at a step
python run_all.py --only compare_all         # one step
python run_all.py --day-plots                # monthly evaluations with plots for every day (slow)
```

| Argument | Effect |
|---|---|
| `--list` | print the steps and exit |
| `--from STEP` | start at this step and run all following steps |
| `--only STEP` | run only this step |
| `--day-plots` | per-day plots for every day in the monthly evaluations; default: only the example days |

## Steps

The months are taken from the day directories in `data_dir`.

| Step | Command |
|---|---|
| `compare_<YYYY-MM>` | `python -m evaluation.compare_erp --month <YYYY-MM> --plot-days <EXAMPLE_DAYS>`, one step per month; day plots only for the example days of the thesis detail figures (`geometry_statistics.EXAMPLE_DAYS`: 2026-01-15, 2026-04-17), in `<output_dir>/<YYYY-MM>/days/<date>/` |
| `compare_all` | `python -m evaluation.compare_erp --all` |
| `geometry` | `python -m evaluation.argument_of_latitude --geometry` |
| `beta_improvement` | `python -m evaluation.beta_improvement --months <all months>` |
| `geometry_statistics` | `geometry_statistics.py` |
| `aol_acc` | `argument_of_latitude.py` |
| `aol_erp` | `python -m evaluation.argument_of_latitude --comparison erp` |
| `scale_factor` | `scale_factor.py` |
| `robustness` | `robustness_excluded_days.py` |
| `aol_acc_sun` | `python -m evaluation.argument_of_latitude --sun-relative` |
| `aol_erp_sun` | `python -m evaluation.argument_of_latitude --comparison erp --sun-relative` |
| `terminator` | `terminator_asymmetry.py` |
| `beta_angle` | `python -m evaluation.beta_angle --start 2025-09-01 --end 2026-08-31` (`BETA_PERIOD`) |
| `highpass_response` | `highpass_response.py` |
| `flux_difference` | `python -m figures.flux_difference --hour 2026-01-15T11:00` (`THESIS_HOUR`) |

Every step runs as its own process with the same Python interpreter, in the repository directory. The run stops at the first step with a non-zero exit code and prints the command to resume (`--from <step>`). Before starting, it stops if the step `robustness` is included and its output file already exists.

## Output

The results of the scripts, as described in their documentation. Each script writes its own log (e.g. `compare_erp_log.txt`); `run_all.py` prints the commands and at the end the duration of every step.

## Configuration

| Constant | Meaning |
|---|---|
| `BETA_PERIOD` | period of the beta angle overview figure |
| `THESIS_HOUR` | hour of the flux difference figure |
