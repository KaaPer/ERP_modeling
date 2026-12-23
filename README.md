# ERP modeling: ERA5 and CERES hourly fluxes in GROOPS

Tools for the master's thesis on Earth radiation pressure (ERP) for precise orbit determination. The GROOPS ERP model was extended by a direct shortwave flux input, so hourly top-of-atmosphere fluxes from ERA5 and CERES SYN1deg can be used instead of the monthly CERES albedo climatology. The scripts in this repository prepare the input data, run the comparison against GRACE-FO 1 accelerometer data and evaluate the results.

## Repository structure

```
.
├── README.md                          this file
├── config.example.json                template for config.json (local directories)
├── run_pipeline.py                    whole processing chain per month: downloads, CERES conversion, GROOPS, evaluation
├── run_all.py                         complete evaluation and all figures in one run
├── common/                            shared modules
│   ├── config.py                      reads config.json, provides the directories to all scripts
│   └── plot_style.py                  common colours and legend placement of all figures
├── download/                          input data
│   ├── download_era5.py               ERA5 TOA radiation, one netCDF per month
│   └── download_itsg.py               GRACE-FO orbits and attitude from ITSG
├── groops/                            GROOPS processing
│   ├── ceres_to_groops.py             CERES SYN1deg-1H -> GROOPS flux files
│   ├── erp_model_loop_all.xml         GROOPS processing script of the thesis (Sep 2025 – Aug 2026)
│   ├── erp_model_month_template.xml   the same processing for one month, filled in by run_pipeline.py
│   └── *.md                           changes to GROOPS and their documentation
├── checks/                            checks of the input data
│   ├── check_accelerometer.py         gaps and missing days in accelerometer data
│   ├── check_climatology.py           check that a GROOPS climatology repeats the same 12 months
│   └── check_sampling.py              sampling interval and gaps of GROOPS instrument files
├── evaluation/                        evaluation chain
│   ├── compare_erp.py                 simulations vs. each other and vs. the accelerometer
│   ├── argument_of_latitude.py        residual change and ERP differences vs. argument of latitude
│   ├── beta_angle.py                  beta angle of GRACE-FO over a period; Sun ephemeris module
│   ├── beta_improvement.py            improvement of hourly inputs vs. beta angle
│   ├── geometry_statistics.py         beta-angle numbers for the thesis text from the daily geometry
│   ├── scale_factor.py                scale factor of the hourly ERP change from the accelerometer residuals
│   ├── robustness_excluded_days.py    excluded days recomputed, results with and without them
│   └── terminator_asymmetry.py        symmetry of the two terminator crossings (time-tag check)
├── figures/                           stand-alone thesis figures
│   ├── highpass_response.py           frequency response of the 6 h high-pass
│   └── flux_difference.py             ERA5 − CERES reflected SW exitance for one hour, as netCDF
└── documentation/                     detailed usage of every script, same subfolders as the code
```

All scripts are started as modules from the repository root, e.g. `python -m evaluation.compare_erp --month 2026-03`; only `run_all.py` is started directly.

## Configuration

All scripts read the local directories from `config.json` in the repository root, via `common/config.py`. The file is not tracked by Git; create it once from the template:

```bash
cp config.example.json config.json
```

```json
{
  "data_dir": "~/Data",
  "output_dir": "~/Plots",
  "groops": "groops",
  "groops_data_dir": "~/groops_data"
}
```

| Key | Meaning |
|---|---|
| `data_dir` | input data and GROOPS day directories; the same directory as `DataDir` in `groops/erp_model_loop_all.xml` |
| `output_dir` | root of all results (figures, tables, csv files) |
| `groops` | command that runs GROOPS, e.g. `groops` or `mpiexec -n 8 groops`; only for `run_pipeline.py` |
| `groops_data_dir` | GROOPS data directory (`groopsDataDir`: EOP, ephemerides, space weather, CERES climatology); only for `run_pipeline.py` |

`~` is expanded, relative paths are relative to the repository root. Use forward slashes, also on Windows (`C:/Data`). The subdirectories of `data_dir` are fixed (see [Data layout](#data-layout)).

## Workflow

```
ERA5 (CDS)            CERES SYN1deg-1H        ITSG server
    |                       |                      |
download_era5.py  groops/ceres_to_groops.py   download_itsg.py
    |                       |                      |
NetCdf2GriddedData-   FileConvert (.txt->.dat)    orbit, attitude
TimeSeries                  |                      |
    |                       |                      |
GriddedDataTimeSeries-      |                      |
2Era5Flux                   |                      |
    \_______________________|______________________/
                            |
        GROOPS loop: SimulateAccelerometer (6 runs per day)
        + InstrumentSynchronize with the accelerometer
        (groops/erp_model_loop_all.xml)
                            |
                    compare_erp.py  (per month, --all)
                            |
            argument_of_latitude.py --geometry
                   (daily_geometry.csv)
                            |
        beta_improvement.py + geometry_statistics.py
                            |
          argument_of_latitude.py + scale_factor.py
```

Per day, six simulations are run: ERP only and full non-gravitational model (drag, SRP, ERP, TRP), each with three ERP inputs: CERES climatology (GROOPS default), CERES SYN1deg hourly and ERA5 hourly.

## Scripts

| Script | Purpose | Documentation |
|---|---|---|
| `download/download_era5.py` | Downloads ERA5 `tisr`, `tsr`, `ttr` for whole months and merges them into one netCDF per month; parallel and resumable. | [download_era5.md](documentation/download/download_era5.md) |
| `download/download_itsg.py` | Downloads and unpacks GRACE-FO 1 reduced-dynamic orbits and attitude from the ITSG server; skips existing files, reports data gaps. | [download_itsg.md](documentation/download/download_itsg.md) |
| `groops/ceres_to_groops.py` | Converts CERES SYN1deg-1H SW/LW fluxes into GROOPS GriddedDataTimeSeries files (1° grid, 30 km, spline degree 0), same format as the ERA5 files. | [ceres_to_groops.md](documentation/groops/ceres_to_groops.md) |
| `checks/check_accelerometer.py` | Lists missing and incomplete days and gaps in an accelerometer file before the simulations. | [check_accelerometer.md](documentation/checks/check_accelerometer.md) |
| `checks/check_sampling.py` | Prints number of epochs, median sampling interval and the most frequent intervals (gaps) of GROOPS instrument files in text format (orbit, attitude, accelerometer); binary `.dat` files must be converted with `FileConvert` first. | [check_sampling.md](documentation/checks/check_sampling.md) |
| `checks/check_climatology.py` | Checks whether a GROOPS GriddedDataTimeSeries (text format) is a repeating monthly climatology: monthly nodes and one distinct field per calendar month; lists deviating years. Used to verify the CERES SYN1deg climatology in `groopsDataDir`. | [check_climatology.md](documentation/checks/check_climatology.md) |
| `evaluation/compare_erp.py` | Compares the simulations with each other and with the accelerometer (high-pass < 6 h), per day, month and over the entire time; automatic and manual exclusion of outlier days. | [compare_erp.md](documentation/evaluation/compare_erp.md) |
| `evaluation/argument_of_latitude.py` | Maps the per-bin change of the high-pass residual RMS (or the ERP-only differences) over day × argument of latitude u, with the subsolar point u_sun overlaid; optional bins in u − u_sun. Needs the full daily orbit files and `acc_excluded_days.csv` from `python -m evaluation.compare_erp --all`. With `--geometry`, it only writes `daily_geometry.csv` (β as daily mean over all orbit epochs, declination, mean orbit radius, eclipse flag), the single source of the daily β for all scripts. | [argument_of_latitude.md](documentation/evaluation/argument_of_latitude.md) |
| `evaluation/beta_angle.py` | Computes the beta angle and solar declination of GRACE-FO over a period from the ITSG orbits (overview figure, first epoch of each sample day). Also provides the Sun ephemeris and orbit settings imported by `argument_of_latitude.py`; the daily β of the evaluation comes from `daily_geometry.csv`. | [beta_angle.md](documentation/evaluation/beta_angle.md) |
| `evaluation/beta_improvement.py` | Plots the daily improvement of the hourly inputs over the climatology against the beta angle across all months; plateau-and-breakdown fit with and without declination, tables per \|β\| class (10° bins below 60°, then eclipsed and eclipse-free days) and month or season. Needs `acc_daily_stats.csv` from `python -m evaluation.compare_erp --all` and `daily_geometry.csv` from `python -m evaluation.argument_of_latitude --geometry`. | [beta_improvement.md](documentation/evaluation/beta_improvement.md) |
| `evaluation/geometry_statistics.py` | Beta-angle numbers for the thesis text that the other scripts do not produce: \|β\| range, eclipse threshold and eclipse-free days, correlation of \|β\| with the declination and with the daily RMS of the ERP-only differences, monthly mean \|β\| and declination, geometry of the example days. Needs `daily_geometry.csv` from `python -m evaluation.argument_of_latitude --geometry` and `erp_daily_stats.csv`, `acc_daily_stats.csv` from `python -m evaluation.compare_erp --all`. | [geometry_statistics.md](documentation/evaluation/geometry_statistics.md) |
| `evaluation/scale_factor.py` | Fits the high-pass residual with the climatology to the model change of each hourly input (r0 = k · Δ) per day: scale factor k, correlation, joint fit of both inputs (blend weights), each with and without eclipse transitions; jackknife errors over revolutions; summary per class (\|β\| below 60°, then eclipsed and eclipse-free days) and figure against \|β\|. Needs the full daily orbit files, `acc_excluded_days.csv` from `python -m evaluation.compare_erp --all` and `daily_geometry.csv` from `python -m evaluation.argument_of_latitude --geometry`. | [scale_factor.md](documentation/evaluation/scale_factor.md) |
| `evaluation/terminator_asymmetry.py` | Compares the residual change and the ERP-only differences at mirror-image positions of the day → night (u − u_sun = 90°) and night → day (270°) crossings, per \|β\| class (below and above 60°); an asymmetry indicates a time-tag offset of an input. Needs `acc_z_du.npz` and `erp_z_du.npz` from `python -m evaluation.argument_of_latitude --sun-relative` (with `--comparison erp` for the latter). | [terminator_asymmetry.md](documentation/evaluation/terminator_asymmetry.md) |
| `evaluation/robustness_excluded_days.py` | Robustness check of the automatic exclusion: recomputes the daily `acc` statistics of the excluded days only (and of two retained control days), with the same filter window as `python -m evaluation.compare_erp --all`, by importing `compare_erp.py` unchanged. Writes nothing if the control days deviate from the full run or if the output file exists. Prints the radial results over 327 days (excluded days left out) and 341 days (excluded days included): yearly RMS, its change, mean daily change, best and better days, January. Needs `acc_daily_stats.csv` and `acc_excluded_days.csv` from `python -m evaluation.compare_erp --all`. | [robustness_excluded_days.md](documentation/evaluation/robustness_excluded_days.md) |
| `run_pipeline.py` | Runs the whole processing chain for a range of months: ERA5 and ITSG downloads, CERES conversion, GROOPS (from the month template), then `run_all.py`. Checks the manual prerequisites first, skips steps whose results exist, can resume at a step. | [run_pipeline.md](documentation/run_pipeline.md) |
| `run_all.py` | Runs the complete evaluation and all figures in the order of [Processing a new month](#processing-a-new-month) (one process per script call), stops at the first error and can resume at a step. | [run_all.md](documentation/run_all.md) |

## Thesis figures

Two small scripts produce material for thesis figures that is not part of the evaluation chain. Both write to `output_dir`; the filter response as PDF and PNG with a serif font and Computer Modern math to match LaTeX.

| Script | Figure | Usage | Documentation |
|---|---|---|---|
| `figures/highpass_response.py` | Effective gain \|H(f)\|² of the zero-phase Butterworth high-pass used in `compare_erp.py` (order 4, cut-off 6 h, 10 s sampling), with 1/day and 1/rev to 5/rev marked. Needs no data; prints the gain at 1/day, the cut-off and 1/rev. | `python -m figures.highpass_response` | [highpass_response.md](documentation/figures/highpass_response.md) |
| `figures/flux_difference.py` | Difference of the reflected shortwave exitance ERA5 − CERES SYN1deg-1H for one hour on the 1° CERES grid (ERA5 regridded by area-weighted overlap, as in `GriddedDataTimeSeries2Era5Flux`), saved as `<output_dir>/flux_difference_<YYYYMMDD>T<HHMM>.nc` (variable `M_r_diff` in W/m²). ERA5 is selected by the end of the hour, CERES by its middle. Prints the area-weighted mean and RMS, also stored as file attributes. | `python -m figures.flux_difference --hour 2026-01-15T11:00 --era5 <ERA5 netCDF> --ceres <CERES netCDF>` | [flux_difference.md](documentation/figures/flux_difference.md) |

Without arguments, `flux_difference.py` uses 2026-01-15 11:00–12:00 UTC and the January 2026 files in `data_dir/ERA5` and `data_dir/CERES`.

## GROOPS changes

| Document | Content |
|---|---|
| [groops_erp_model_process.md](groops/groops_erp_model_process.md) | Overview: why and how ERA5 was integrated into the ERP model, design decisions and settings |
| [miscAccelerationsRadiationPressure.md](groops/miscAccelerationsRadiationPressure.md) | Change log and line-by-line explanation of the ERP model with the new shortwave flux input |
| [doc_griddedDataTimeSeries2Era5Flux.md](groops/doc_griddedDataTimeSeries2Era5Flux.md) | Usage of the new program `GriddedDataTimeSeries2Era5Flux` |
| [griddedDataTimeSeries2Era5Flux.md](groops/griddedDataTimeSeries2Era5Flux.md) | Line-by-line explanation of `GriddedDataTimeSeries2Era5Flux` |
| [erp_model_loop_all.xml](groops/erp_model_loop_all.xml) | GROOPS script of the processing chain for Sep 2025 – Aug 2026. Per month: ERA5 import (`NetCdf2GriddedDataTimeSeries`), ERA5 fluxes (`GriddedDataTimeSeries2Era5Flux`), CERES SYN1deg SW/LW (`FileConvert`), and a daily `LoopPrograms` with the six `SimulateAccelerometer` runs and `InstrumentSynchronize` with the accelerometer. All months are enabled; single months can be switched off with `disabled="1"`. `groopsDataDir` and `DataDir` in `<global>` must be set to the local directories. |
| [erp_model_month_template.xml](groops/erp_model_month_template.xml) | One month block of `erp_model_loop_all.xml` (same programs and settings) with placeholders for the month, the file names and the directories; `run_pipeline.py` fills it in from `config.json` and writes the GROOPS script of each month to `<data_dir>/groops_scripts/`. |

Summary of the changes:

- `MiscAccelerationsRadiationPressure`: new optional input `inputfileShortwaveFluxTimeSeries` (reflected SW flux in W/m², used without illumination geometry; mutually exclusive with albedo).
- New program `GriddedDataTimeSeries2Era5Flux`: ERA5 accumulations → SW/LW flux files on the CERES grid.

## Data layout

```
<data_dir>/
├── ERA5/                 merged ERA5 netCDF per month
├── CERES/                CERES SYN1deg-1H netCDF per month
├── Orbit/                GRACEFO-1_reducedDynamicOrbit_<date>.txt
├── Attitude/             GRACEFO-1_attitude_<date>.txt
├── Grace_Acc/            gracefo1_accelerometer_<YYYY-MM>.dat (calibrated, provided manually)
├── groops_scripts/       GROOPS scripts generated by run_pipeline.py
├── *_sw.dat, *_lw.dat    ERP flux files (ERA5, CERES) for GROOPS
└── <YYYY-MM-DD>/         simulations and synchronized accelerometer per day
```

Results are written to `<output_dir>/` (`<YYYY-MM>/`, `all/`, `beta_comparison/`, `robustness/`; `argument_of_latitude/` and `scale_factor/` inside `all/` or `<YYYY-MM>/`).

## Processing a new month

`run_pipeline.py` runs the whole chain for a range of months, see [run_pipeline.md](documentation/run_pipeline.md):

```bash
python run_pipeline.py --start 2026-03 --end 2026-03
```

Manual prerequisites: the CERES SYN1deg-1H subset of the month in `<data_dir>/CERES/`, the calibrated accelerometer in `<data_dir>/Grace_Acc/`, GROOPS (tag `erp-modeling-v1`) with its data, `groops` and `groops_data_dir` in `config.json`, and the CDS token in `~/.cdsapirc`. The single steps, run by hand:

```bash
python -m download.download_era5 2026-03
python -m download.download_itsg --start 2026-03-01 --end 2026-03-31
python -m groops.ceres_to_groops CERES_SYN1deg-1H_Terra-Aqua-NOAA20_Ed4.2_Subset_20260301-20260331.nc
# GROOPS: groops/erp_model_month_template.xml filled in for the month (run_pipeline.py writes it to
# <data_dir>/groops_scripts/erp_model_2026-03.xml), then: groops erp_model_2026-03.xml
python -m evaluation.compare_erp --month 2026-03
```

After all months, `python run_all.py` runs the complete evaluation and all figures (see [run_all.md](documentation/run_all.md)). The steps are: `python -m evaluation.compare_erp --month` for every month, `python -m evaluation.compare_erp --all`, `python -m evaluation.argument_of_latitude --geometry`, `python -m evaluation.beta_improvement`, `python -m evaluation.geometry_statistics`, `python -m evaluation.argument_of_latitude`, `python -m evaluation.argument_of_latitude --comparison erp`, `python -m evaluation.scale_factor`, `python -m evaluation.robustness_excluded_days`, `python -m evaluation.argument_of_latitude --sun-relative`, `python -m evaluation.argument_of_latitude --comparison erp --sun-relative`, `python -m evaluation.terminator_asymmetry`, and the figures `beta_angle.py`, `highpass_response.py`, `flux_difference.py`.

## Figure style

All figures take their colours from `common/plot_style.py`. Every data set has one fixed colour, and a difference gets the colour of the model it evaluates, so that the same data can be recognized across figures: accelerometer black, CERES climatology blue, CERES hourly green, ERA5 hourly orange, ERA5 − CERES hourly purple, β cyan, solar declination olive. Statistics (class medians, means, fits) are black squares and dashed lines, reference lines and harmonics grey. Legends are placed below the panels so that they do not cover data. A new data set needs an entry in `COLORS` in `common/plot_style.py`; otherwise the plot stops with an error instead of reusing a colour.

## Requirements

- GROOPS with the changes described in `groops/`: fork [KaaPer/groops](https://github.com/KaaPer/groops) of [groops-devs/groops](https://github.com/groops-devs/groops), tag [`erp-modeling-v1`](https://github.com/KaaPer/groops/releases/tag/erp-modeling-v1) (commit `bb981f0de4224b4278c64cce0f0e37cb3785c5a9`). This is the state used to create the data. The changes are proposed upstream in pull request [#457](https://github.com/groops-devs/groops/pull/457).
- Python 3.9+: `numpy`, `scipy`, `matplotlib`, `pandas`, `xarray`, `netCDF4`, `cdsapi`, `tqdm`
- For `download/download_era5.py`: a CDS account with the licence of *ERA5 hourly data on single levels* accepted, and the personal access token in `~/.cdsapirc` (Windows: `%USERPROFILE%\.cdsapirc`), see [download_era5.md](documentation/download/download_era5.md)

```bash
pip install numpy scipy matplotlib pandas xarray netCDF4 cdsapi tqdm
```
