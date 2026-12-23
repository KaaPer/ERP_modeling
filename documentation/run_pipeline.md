# run_pipeline.py

Runs the whole processing chain for a range of months: downloads, CERES conversion, GROOPS processing and, at the end, the evaluation with `run_all.py`.

## Prerequisites

Checked before any step is started; the run stops with a list of everything that is missing.

| Prerequisite | Needed by |
|---|---|
| CERES SYN1deg-1H subset of the month in `<data_dir>/CERES/`, file name `CERES_SYN1deg-1H_*_Subset_<YYYYMMDD>-<YYYYMMDD>.nc` (first and last day of the month; exactly one file), from the CERES ordering tool (manual) | `ceres` |
| calibrated accelerometer `<data_dir>/Grace_Acc/gracefo1_accelerometer_<YYYY-MM>.dat` (manual) | `groops` |
| CDS token in `~/.cdsapirc` (Windows: `%USERPROFILE%\.cdsapirc`), see [download_era5.md](download/download_era5.md) | `era5` |
| `groops` in `config.json`: the GROOPS command, found in the `PATH`; GROOPS built from tag `erp-modeling-v1` | `groops` |
| `groops_data_dir` in `config.json`: the GROOPS data directory, with EOP and space weather covering the months | `groops` |

Prerequisites of steps that are skipped (results exist) are not required.

## Usage

```bash
python run_pipeline.py --start 2025-09 --end 2026-08             # all months, then the evaluation
python run_pipeline.py --start 2026-03 --list                    # steps, commands and what is done
python run_pipeline.py --start 2026-03 --from groops_2026-03     # resume at a step
python run_pipeline.py --start 2026-03 --only ceres_2026-03 --force
python run_pipeline.py --start 2026-03 --no-evaluation
```

| Argument | Effect |
|---|---|
| `--start YYYY-MM` | first month (required) |
| `--end YYYY-MM` | last month; default `--start` |
| `--list` | print the steps with their commands, mark those that are done, and exit |
| `--from STEP` | start at this step and run all following steps |
| `--only STEP` | run only this step |
| `--force` | run steps even if their results exist |
| `--no-evaluation` | skip `run_all.py` at the end |

## Steps

Per month, in this order:

| Step | Command | Skipped when |
|---|---|---|
| `era5_<YYYY-MM>` | `python -m download.download_era5 <YYYY-MM>` | never; the script skips an existing month itself |
| `itsg_<YYYY-MM>` | `python -m download.download_itsg --start <first day> --end <last day>` | never; the script skips existing files itself |
| `ceres_<YYYY-MM>` | `python -m groops.ceres_to_groops <CERES file>` | both text files `ceres-syn1deg-1h_{sw,lw}_*.txt` of the month exist |
| `groops_<YYYY-MM>` | `<groops> <data_dir>/groops_scripts/erp_model_<YYYY-MM>.xml` | the ERA5 and CERES flux files (`.dat`) and the six simulation files of every day of the month exist |

then once `evaluation`: `python run_all.py` (see [run_all.md](run_all.md)). `run_all.py` does not overwrite the robustness output; for a repeated evaluation use an empty `output_dir` or run with `--no-evaluation` and start `run_all.py` separately.

Every step runs as its own process with the same Python interpreter, in the repository directory. The run stops at the first step with a non-zero exit code and prints the command to resume.

## GROOPS script

For each month, `groops/erp_model_month_template.xml` is filled in and written to `<data_dir>/groops_scripts/erp_model_<YYYY-MM>.xml`, which is kept as a record of the processing. The template is one month block of `groops/erp_model_loop_all.xml` with the same programs and settings; filled in for a month, it reproduces that month's block exactly. It contains:

| Placeholder | Value |
|---|---|
| `data_dir`, `groops_data_dir` | from `config.json` (`DataDir`, `groopsDataDir` in `<global>`) |
| `month` | `YYYY-MM` (comments, accelerometer file) |
| `mjd_start`, `mjd_end` | MJD of the first day of the month and of the next month (daily loop) |
| `era5_first`, `first_h00`, `next_h00` | time tags of the file names of `download_era5.py` and `ceres_to_groops.py` |

After the GROOPS step, the run reports if not all simulation files exist, e.g. for days without orbit data. Days without accelerometer data have simulations but no synchronized `accelerometer.txt`; `compare_erp.py` skips them.
