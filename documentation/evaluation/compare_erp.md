# compare_erp.py

Compares simulated non-gravitational accelerations of GRACE-FO 1 (GROOPS `SimulateAccelerometer`) with each other and with the calibrated accelerometer, day by day, per month and over the entire time. The focus is the effect of the Earth radiation pressure (ERP) input data: CERES SYN1deg monthly climatology, CERES SYN1deg hourly fluxes and ERA5 hourly fluxes.

## Requirements

- Python 3.9+
- `numpy`, `scipy`, `matplotlib`, `tqdm`

```bash
pip install numpy scipy matplotlib tqdm
```

## Input

One directory per day below `DATA_DIR` (`data_dir` in `config.json`), named `YYYY-MM-DD`, as written by the GROOPS loop:

| File | Content |
|---|---|
| `accelerometer.txt` | calibrated accelerometer, synchronized to the simulation epochs |
| `simulate-accelerometer_CERES-albedo.txt` | full model (drag, SRP, ERP, TRP), ERP from the CERES climatology |
| `simulate-accelerometer_CERES-syn1deg.txt` | full model, ERP from CERES SYN1deg hourly fluxes |
| `simulate-accelerometer_ERA5.txt` | full model, ERP from ERA5 hourly fluxes |
| `simulate-accelerometer_*_erp_only.txt` | the same three, ERP only (`factorSolarRadiation` = `factorThermalRadiation` = 0) |

All files are GROOPS ACCELEROMETER instrument files in text format, in the satellite reference frame (SRF). Other directories in `DATA_DIR` (`ERA5`, `CERES`, `Orbit`, ...) are ignored.

A day is skipped for a comparison if any of its files is missing (e.g. no accelerometer data or no orbit). The log lists these days.

## Usage

```bash
python -m evaluation.compare_erp --month 2026-05                    # one month
python -m evaluation.compare_erp --start 2026-05-01 --end 2026-05-15 # any period
python -m evaluation.compare_erp --all                              # all day directories together
python -m evaluation.compare_erp                                    # period from PERIOD in the script
```

### Options

| Option | Effect |
|---|---|
| `--month YYYY-MM` | evaluate one calendar month |
| `--start YYYY-MM-DD --end YYYY-MM-DD` | evaluate a period (both required) |
| `--all` | evaluate all day directories; per-day plots off by default |
| `--exclude DAY [DAY ...]` | exclude days from the accelerometer comparison, in addition to the rules |
| `--no-auto-exclude` | disable the automatic exclusion rule |
| `--day-plots` / `--no-day-plots` | write / skip the plots for every single day (statistics are always computed) |
| `--plot-days YYYY-MM-DD ...` | plots only for these days, e.g. the example days of the thesis; days outside the period are ignored; not combinable with `--day-plots` / `--no-day-plots` |

`--all` cannot be combined with `--month`, `--start` or `--end`.

### Typical workflow

```bash
# all months in parallel, then the entire time
for m in 2025-09 2025-10 2025-11 2025-12 2026-01 2026-02 2026-03 2026-04 2026-05 2026-06 2026-07 2026-08; do
    python -m evaluation.compare_erp --month $m > /dev/null 2>&1 &
done
wait && python -m evaluation.compare_erp --all

# sensitivity test: all days, no exclusion
python -m evaluation.compare_erp --all --no-auto-exclude
```

## Comparisons

Configured in `COMPARISONS`.

### `erp`: ERP models against each other

ERP-only simulations, no filtering:

| Difference | Shows |
|---|---|
| `CERES-1h_ERP − CERES-clim_ERP` | effect of the temporal resolution (same dataset) |
| `ERA5-1h_ERP − CERES-clim_ERP` | ERA5 against the GROOPS default |
| `ERA5-1h_ERP − CERES-1h_ERP` | effect of the dataset (same resolution) |

### `acc`: full models against the accelerometer

Residuals `ACC − model` for the three full simulations. The accelerometer is the reference.

The calibrated accelerometer has its bias and all periods longer than about 6 h fitted to a model with the CERES climatology during calibration. Only the short periods are an independent reference, so the residuals are **high-pass filtered** (periods < 6 h) before RMS, maximum, plots and spectra. The bias comparison (mean) is therefore not meaningful against this accelerometer; the reported mean is the unfiltered value, for information only.

## Processing

1. **Reading and alignment.** All files of a comparison are read and reduced to the epochs common to all of them (matched to 1 ms). When several days are combined, the duplicate midnight epoch is removed.
2. **Differences** `a − b` per axis (x, y, z in the SRF).
3. **High-pass** (`acc` only): zero-phase Butterworth (order `HIGHPASS_ORDER` = 4, forward and backward), cut-off `highpass_hours` = 6 h. Each contiguous segment is filtered separately; gaps longer than 1.5 sampling intervals split the series. One cut-off period is mirrored at the segment ends.
4. **Neighbour days**: for the daily evaluation, each day is filtered together with its directly adjacent days, and only the day itself is evaluated. This keeps filter edge effects out of the daily statistics.
5. **Statistics per difference and axis**: mean, RMS, maximum of |difference|, relative difference (RMS of the difference / RMS of the subtrahend).

## Excluding days

Applies to the `acc` comparison. The `erp` comparison is never affected, since accelerometer problems and drag errors do not enter the ERP-only simulations.

### Automatic rule

Configured per comparison:

```python
"auto_exclude": {"reference": "ACC − CERES-clim", "factors": {"x": 2.0, "z": 1.5}},
```

A day is excluded if the daily RMS of the reference residual exceeds the factor times the **median of its calendar month**, in any of the listed axes:

- **x > 2.0 × median**: along-track; catches geomagnetic storms, where the thermosphere model (JB2008) misses the density response and drag errors dominate the residual.
- **z > 1.5 × median**: radial; catches accelerometer events and other non-ERP effects that elevate all models equally.

The rule is evaluated after the daily statistics and before the period evaluation. Monthly medians are used because drag residuals vary strongly with solar and geomagnetic activity over the year. Monthly runs and `--all` therefore exclude the same days.

### Manual exclusion

In addition to the rule:

- in the code: `"exclude_days": ["2026-03-20", ...]` in `COMPARISONS`
- on the command line: `--exclude 2026-03-20 2026-03-22`

### Documentation of excluded days

The log lists the rule, the monthly medians and every excluded day with its reason, e.g.

```
acc: automatic exclusion: daily RMS(ACC − CERES-clim) > 2 x median in x, 1.5 x median in z
acc: monthly medians of the daily RMS(ACC − CERES-clim) [nm/s²]:
  2026-03  x 28.400, z 1.897
acc: automatically excluded 2 day(s):
  2026-03-20  x: 70.80 nm/s² = 2.49 x median 2026-03 (> 2); z: 3.18 nm/s² = 1.68 x median 2026-03 (> 1.5)
  2026-03-22  x: 59.40 nm/s² = 2.09 x median 2026-03 (> 2)
```

`period/<comparison>_excluded_days.csv` contains all excluded days with rule (`manual` / `automatic`) and reason. The per-day plots of excluded days are still written, so they can be inspected.

## Output

Below `OUT_DIR` (`output_dir` in `config.json`), one folder per evaluation: `<YYYY-MM>` for `--month`, `<start>_<end>` for a period, `all` for `--all`.

```
<output_dir>/<period>/
├── compare_erp_log.txt
├── days/<YYYY-MM-DD>/<comparison>/      per day (if day plots are on)
└── period/
    ├── <comparison>/                    all days of the period together
    ├── <comparison>_daily_rms.png
    ├── <comparison>_daily_mean.png
    ├── <comparison>_daily_stats.csv
    ├── <comparison>_daily_summary.csv
    └── <comparison>_excluded_days.csv   (acc, if days were excluded)
```

### Plots per comparison folder

| File | Content |
|---|---|
| `<c>_overview.png` (+ `_detail`) | all series of the comparison, per axis |
| `<c>_<a>_minus_<b>.png` (+ `_detail`) | both series, their difference and statistics boxes |
| `<c>_differences.png` (+ `_detail`) | all differences overlaid (e.g. residuals of all models) |
| `<c>_spectra.png` | amplitude spectra of the differences, log-log, in cycles per revolution |
| `<c>_spectra_zoom.png` | 0–20 cycles per revolution, orbit harmonics (grey, dotted) and harmonics of the hourly steps (grey, dashed) marked |
| `<c>_rms_summary.png` | RMS of every difference, one panel per axis with its own zoomed scale |
| `<c>_stats.csv` | statistics of the period, in m/s² |

Colours follow `common/plot_style.py` (each series and each difference has a fixed colour in all figures); the legend is placed below the panels. The detail plots show the window `DETAIL` (hours 3–8 by default; for multi-day periods, of the first days). All plots are in nm/s² without offset or exponent scaling. Spectra use a Hann window; the orbital frequency is estimated from the data (strongest peak between 12 and 18 cycles per day in z, fallback `REVS_PER_DAY`).

### Daily statistics

| File | Content |
|---|---|
| `<c>_daily_rms.png` | daily RMS of every difference per axis over the days |
| `<c>_daily_mean.png` | daily mean per axis over the days |
| `<c>_daily_stats.csv` | all daily values (m/s²); input for `plot_beta_improvement.py` |
| `<c>_daily_summary.csv` | mean, std, min, max of the daily RMS and mean of the daily means (nm/s²) |

For comparisons against a common reference (`acc`), the log also counts on how many days each model has the smallest residual RMS, per axis.

## Configuration constants

| Constant | Default | Meaning |
|---|---|---|
| `DATA_DIR` | `data_dir` from `config.json` | day directories |
| `OUT_DIR` | `output_dir` from `config.json` | output root |
| `PERIOD` | `("2026-05-01", "2026-05-31")` | period if no option is given |
| `FILES` | | name → (file, label) of all series |
| `COMPARISONS` | `erp`, `acc` | series, pairs, mean removal, high-pass, exclusions |
| `HIGHPASS_ORDER` | 4 | Butterworth order |
| `PER_DAY_PLOTS` | `True` | default for per-day plots of months and periods |
| `DETAIL` | `(3, 8)` | window of the detail plots [hours since start] |
| `SPECTRUM_ZOOM` | 20 | upper limit of the zoomed spectrum [cycles per revolution] |
| `REVS_PER_DAY` | 15.2 | fallback orbital frequency |

## Runtime

- One month with per-day plots: a few minutes; months can run in parallel.
- `--all` over a year: noticeably longer (about 3 million epochs per series, year-long spectra); a few GB of RAM.
- The log is written line by line, so it can be followed with `tail -f` while the script runs. A progress bar per comparison is shown on the console (stderr) but not written to the log.

## Related scripts

| Script | Purpose |
|---|---|
| `beta_improvement.py` | daily improvement of the hourly inputs over the climatology against the beta angle, from `acc_daily_stats.csv` of all months |
| `beta_angle.py` | beta angle of GRACE-FO from the ITSG orbits |
| `check_accelerometer.py` | missing and incomplete days in an accelerometer file |
