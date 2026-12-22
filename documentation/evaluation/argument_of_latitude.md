# argument_of_latitude.py

Maps the accelerometer residuals and the ERP-only differences of GRACE-FO 1 over day × argument of latitude u. The map shows where along the orbit the hourly ERP inputs (CERES SYN1deg hourly, ERA5 hourly) change the residual compared to the CERES SYN1deg monthly climatology, and whether the change lies on the day side (around the subsolar point) or on the night side. The radial component z is the default; with `--sun-relative` it is the figure `acc_z_du` in Section 5.3 of the thesis.

With `--geometry`, the script only writes the daily orbit geometry (β, |β|, solar declination, mean orbit radius, eclipse flag) to `daily_geometry.csv`, the single source of the daily β for all scripts.

## Requirements

- Python 3.9+
- `numpy`, `scipy`, `matplotlib`, `tqdm`
- `compare_erp.py` and `beta_angle.py` in the package `evaluation`

```bash
pip install numpy scipy matplotlib tqdm
```

The script imports from the two other scripts, so changes there (file names, high-pass cut-off, series of a comparison, paths) apply here too:

| From | Used |
|---|---|
| `compare_erp.py` | `DATA_DIR`, `OUT_DIR`, `FILES`, `COMPARISONS`, `AXES`, `UNIT`, `find_days`, `available_days`, `load_and_align`, `highpass` |
| `beta_angle.py` | `ORBIT_DIR`, `SATELLITE`, `sun_direction` (solar declination), `sun_direction_crf` (β, u_sun) |

## Input

| Input | Location |
|---|---|
| simulations and synchronized accelerometer | `DATA_DIR/<YYYY-MM-DD>/`, the same files as for `compare_erp.py` |
| reduced-dynamic orbit, complete day | `ORBIT_DIR/GRACEFO-1_reducedDynamicOrbit_<YYYY-MM-DD>.txt` (`download_itsg.py`) |
| reduced-dynamic orbit (`--geometry` only) | all files `ORBIT_DIR/GRACEFO-1_reducedDynamicOrbit_*.txt`; no simulations needed |
| excluded days (`acc` only) | `OUT_DIR/all/period/acc_excluded_days.csv`, written by `python -m evaluation.compare_erp --all` |

Unlike `beta_angle.py`, the script needs the complete orbit files locally and does not stream them from the ITSG server.

A day is skipped if any of its simulation files is missing or if there is no orbit file. The console lists these days. If `acc_excluded_days.csv` does not exist, a warning is printed and no day is excluded, so run `python -m evaluation.compare_erp --all` first.

## Usage

```bash
python -m evaluation.argument_of_latitude                          # acc, z, all day directories
python -m evaluation.argument_of_latitude --comparison erp         # ERP-only differences
python -m evaluation.argument_of_latitude --axis x                 # other axis
python -m evaluation.argument_of_latitude --sun-relative           # bins in u − u_sun
python -m evaluation.argument_of_latitude --month 2026-01          # one month
python -m evaluation.argument_of_latitude --geometry               # only the daily geometry file
```

### Options

| Option | Effect |
|---|---|
| `--comparison {acc,erp}` | residual change against the accelerometer (default) or ERP-only differences |
| `--axis {x,y,z}` | axis in the SRF, default `z` |
| `--sun-relative` | bin in u − u_sun instead of u |
| `--month YYYY-MM` | evaluate one calendar month (the first and last day are filtered with their neighbours in the adjacent months); default: all day directories |
| `--geometry` | only write the daily geometry file for all orbit files in `ORBIT_DIR`; all other options are ignored |

## Comparisons

Pairs configured in `MODELS`, one panel each.

### `acc`: residual change per bin

Residuals `ACC − model`, high-pass filtered (< 6 h) as in `compare_erp.py`. Per bin, the RMS of each residual is compared with the residual of the climatology:

```
change [%] = 100 · (RMS(ACC − model) / RMS(ACC − CERES-clim) − 1),   model = CERES-1h, ERA5-1h
```

Negative values mean the residual is smaller than with the climatology, i.e. the model is closer to the accelerometer.

### `erp`: ERP models per bin

Mean of the signed ERP-only differences per bin, unfiltered, in nm/s²:

| Difference | Shows |
|---|---|
| `CERES-1h_ERP − CERES-clim_ERP` | effect of the temporal resolution (same dataset) |
| `ERA5-1h_ERP − CERES-clim_ERP` | ERA5 against the GROOPS default |
| `ERA5-1h_ERP − CERES-1h_ERP` | effect of the dataset (same resolution) |

The mean, not the RMS, keeps the sign, so day and night side can be distinguished.

## Processing

1. **Reading and alignment.** For each day, the files are read with `compare_erp.load_and_align`. For `acc`, each day is read together with its directly adjacent days, so the high-pass has no edge effects inside the day. Neighbours are taken from all available days, including excluded days and days of the adjacent month with `--month`, as in `python -m evaluation.compare_erp --all`.
2. **High-pass** (`acc` only) with `compare_erp.highpass`, identical to the daily evaluation in `compare_erp.py`.
3. **Geometry.** For every orbit epoch (CRF), the orbit normal n = r × v / |r × v|, the node direction e_Ω = z × n / |z × n| and the in-plane direction e_⊥ = n × e_Ω (90° ahead of the node) are formed. Then
   - u = atan2(r · e_⊥, r · e_Ω): argument of latitude, 0° at the ascending node, 90° at the northernmost point
   - u_sun = atan2(s · e_⊥, s · e_Ω), with s the Sun direction in the CRF from `beta_angle.sun_direction_crf`: argument of latitude of the Sun projected onto the orbit plane, i.e. the subsolar point of the orbit. The day side is centred on u_sun, the night side on u_sun + 180°.
4. **Interpolation.** u and u_sun are unwrapped, interpolated linearly to the accelerometer epochs and wrapped back to [0°, 360°).
5. **Eclipse boundaries** (`--sun-relative` only). Per day, beta = arcsin of the daily mean of n · s over all epochs of the orbit file and the mean orbit radius r give the shadow entry and exit of a cylindrical Earth shadow of radius `R_EARTH`:
   ```
   cos(du_e) = −sqrt(1 − (R/r)²) / cos(beta),   boundaries at du_e and 360° − du_e
   ```
   There is no eclipse for |beta| > arcsin(R/r), about 68° at GRACE-FO altitude.
6. **Binning.** The epochs of the day [00:00, 24:00) are grouped into bins of `BIN` = 5° (72 bins) in u, or in u − u_sun with `--sun-relative`. Per bin: RMS (`acc`) or mean (`erp`).
7. **Map.** Days × bins over the full calendar; missing and excluded days remain empty columns.

## Excluding days

Applies to `acc` only, as in `compare_erp.py`. The script does not apply its own rule; it reads `acc_excluded_days.csv`, so `compare_erp.py` stays the single source of truth for excluded days. Excluded days are not evaluated, but they remain filter neighbours of the adjacent days, as in `compare_erp.py`, where the automatic exclusion is applied after the daily statistics. Manual exclusions therefore go into `compare_erp.py` (`exclude_days` or `--exclude`), followed by a new `python -m evaluation.compare_erp --all`.

## Daily geometry (`--geometry`)

One row per orbit file, computed from all epochs of the day (`normal_beta_radius`, the same function as for the eclipse boundaries of the map):

| Column | Meaning |
|---|---|
| `day` | YYYY-MM-DD |
| `beta`, `abs_beta` | arcsin of the daily mean of n · s [deg] |
| `declination` | arcsin of the daily mean of s_z [deg] |
| `radius` | mean orbit radius [m] |
| `eclipse` | 1 if \|sin beta\| < R_EARTH / radius (cylindrical shadow), else 0 |
| `epochs` | number of orbit epochs (8641 for a complete day at 10 s) |

All orbit files are written, including excluded days and days outside the evaluated period. The reading scripts select their days.

## Output

Below `OUT_DIR` (`output_dir` in `config.json`): `all/argument_of_latitude/` or `<YYYY-MM>/argument_of_latitude/` with `--month`. File names are `<comparison>_<axis>_<u|du>`, e.g. `acc_z_u`.

```
<output_dir>/<all|YYYY-MM>/argument_of_latitude/
├── <comparison>_<axis>_<u|du>.png
├── <comparison>_<axis>_<u|du>.pdf
└── <comparison>_<axis>_<u|du>.npz
```

| File | Content |
|---|---|
| `.png` (200 dpi), `.pdf` | map day × u, one panel per pair, labelled (a), (b), (c); diverging colour scale symmetric around 0; legend below the panels. With u: u_sun (black) and u_sun + 180° (grey) overlaid. With `--sun-relative`: antisolar line at 180° (subsolar is the lower and upper edge) and the eclipse entry and exit per day |
| `.npz` | `days`, `u_sun` (daily circular mean, deg), `beta` (deg), `radius` (mean orbit radius, m), `bin` (deg) and one array [days × bins] per pair, named `<a>_minus_<b>` |

With `--geometry`: `OUT_DIR/all/period/daily_geometry.csv`.

The panels have no titles, so the caption must name them. The console prints the assignment, e.g.

```
panels: (a) ACC − CERES-1h, (b) ACC − ERA5-1h
```

## Configuration constants

| Constant | Default | Meaning |
|---|---|---|
| `BIN` | 5.0 | bin width [deg] |
| `EXCLUDED_CSV` | `OUT_DIR/all/period/acc_excluded_days.csv` | excluded days from `compare_erp.py` |
| `GEOMETRY_CSV` | `OUT_DIR/all/period/daily_geometry.csv` | output of `--geometry` |
| `R_EARTH` | 6378137.0 | radius of the shadow cylinder [m] |
| `CLIP` | `{"acc": 60.0, "erp": 4.0}` | colour range ± [% / nm/s²]; adjust to the data |
| `MODELS` | see Comparisons | pairs per comparison, one panel each |
| `SHORT` | | short labels in the panel titles |

## Notes

- **Per-bin vs. daily change.** The per-bin change is not the daily change of `beta_improvement.py`: RMS ratios do not average, so the mean over the bins differs from the change of the daily RMS. The map is not comparable numerically with the regression of the daily change.
- **Night side.** On the night side the ERP inputs differ only in the longwave flux; the residuals of all models are nearly equal there and the change scatters around 0.
- **Bin coverage.** One bin covers about 15 passes of about 80 s per day, i.e. roughly 20 min or 120 epochs at 10 s sampling. Single cells scatter; patterns over weeks are meaningful, single cells are not.
- **Overlay.** The plotted u_sun is the daily circular mean; it drifts by about 1° per day (Sun motion and nodal precession). The binning itself uses u_sun per epoch.
- **Eclipse model.** Cylindrical shadow without penumbra, equatorial radius, daily mean beta and radius. The boundaries are accurate to a few degrees, enough to identify the shadow transitions in the map; they are not the shadow function used in GROOPS.
- **Sun ephemeris.** Low-precision formula, accuracy about 0.01°; the frame difference mean-of-date vs. CRF (about 0.4° in 2026) is far below the bin width.
- **Day boundary.** The midnight epoch belongs to the next day here; `compare_erp.py` counts it in both days. Negligible for the statistics.
- **Orbit gaps.** Gaps in the orbit file are bridged by the linear interpolation of u. If a day shows a striped pattern, check its orbit file (`check_sampling.py`).

## Runtime

For `acc`, every day is read together with its neighbours, so each day is read three times, as in the daily evaluation of `compare_erp.py`. Reading the files dominates; binning and plotting are fast. `erp` reads every day once. `--geometry` reads each orbit file once. A progress bar is shown on the console (stderr).

## Related scripts

| Script | Purpose |
|---|---|
| `compare_erp.py` | daily statistics, high-pass, excluded days; must run with `--all` first |
| `beta_angle.py` | Sun ephemeris used here; yearly β figure |
| `beta_improvement.py` | daily change against the beta angle; reads `daily_geometry.csv` |
| `scale_factor.py` | scale factor of the model change; reads `daily_geometry.csv` |
| `download_itsg.py` | complete daily orbit files |
