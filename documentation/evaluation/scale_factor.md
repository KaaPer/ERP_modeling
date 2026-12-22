# scale_factor.py

Estimates per day how much of the change caused by the hourly ERP inputs is confirmed by the GRACE-FO 1 accelerometer. The daily relative change of the residual RMS (`compare_erp.py`, `beta_improvement.py`) only shows whether the residual gets smaller; the scale factor k shows why it does not: change too large, unrelated to the actual error, or in the wrong direction.

## Requirements

- Python 3.9+
- `numpy`, `matplotlib`, `tqdm`
- `compare_erp.py`, `beta_angle.py` and `argument_of_latitude.py` in the package `evaluation`
- daily geometry file from `python -m evaluation.argument_of_latitude --geometry`

## Usage

```bash
python -m evaluation.scale_factor                  # radial axis z, all day directories
python -m evaluation.scale_factor --axis x
python -m evaluation.scale_factor --month 2026-01
```

| Argument | Effect |
|---|---|
| `--axis {x,y,z}` | axis in the SRF (default `z`) |
| `--month YYYY-MM` | one calendar month, filtered with the neighbours in the adjacent months (default: all day directories) |

Run `python -m evaluation.compare_erp --all` first (the excluded days are read from `acc_excluded_days.csv`) and `python -m evaluation.argument_of_latitude --geometry` (β, declination, radius and eclipse flag are read from `daily_geometry.csv`).

## Input

| Input | Location |
|---|---|
| accelerometer and full simulations (CERES-clim, CERES-1h, ERA5-1h) | `DATA_DIR/<YYYY-MM-DD>/`, the files of the `acc` comparison in `compare_erp.py` |
| reduced-dynamic orbit, complete day | `ORBIT_DIR/GRACEFO-1_reducedDynamicOrbit_<YYYY-MM-DD>.txt` (u and u_sun for the eclipse mask) |
| daily geometry | `OUT_DIR/all/period/daily_geometry.csv` |
| excluded days | `OUT_DIR/all/period/acc_excluded_days.csv` |

Days with missing files, without an orbit or without a row in `daily_geometry.csv` are skipped and listed on the console.

## Method

All series are high-pass filtered (< 6 h) as in `compare_erp.py`, each day together with its adjacent days; only the day itself is evaluated. Neighbours are taken from all available days, including excluded days and days of the adjacent month with `--month`, so every day is filtered as in `python -m evaluation.compare_erp --all`. Excluded days are not evaluated.

| Quantity | Definition |
|---|---|
| residual | r0 = ACC − full_clim |
| change | Δ_m = full_m − full_clim, m = CERES-1h, ERA5-1h (only the ERP input differs, so Δ_m is the ERP change) |
| fit | r0 = k_m · Δ_m + ε, least squares without offset |
| scale factor | k_m = ⟨r0, Δ_m⟩ / ⟨Δ_m, Δ_m⟩ |
| correlation | ρ_m = corr(r0, Δ_m) |
| joint fit | r0 = k_1 · Δ_CERES + k_2 · Δ_ERA5 + ε (weights of a blended input) |

Other model errors (drag, SRP, accelerometer noise) end up in ε, not in k, as long as they are not correlated with Δ. They make k less certain but do not shift it.

The daily relative change follows exactly from k:

```
RMS²(r0 − Δ) = RMS²(r0) − (2k − 1) · RMS²(Δ)      ->  smaller residual  iff  k > 0.5
```

The script recomputes the change from k and compares it with the directly computed change (identity check).

**Standard errors**: jackknife over revolutions (delete one revolution, about 15 per day). Epochs within a revolution are correlated, so the naive regression error would be too small.

**Eclipse transitions**: SRP errors at shadow entry and exit share the day/night pattern of Δ and could bias k. Every fit is therefore repeated without the epochs within ±`MASK_DEG` of the shadow boundaries (cylindrical shadow from β and the mean orbit radius in `daily_geometry.csv`, boundaries as in `argument_of_latitude.py`).

**Geometry**: β, |β|, solar declination, mean orbit radius and the eclipse flag of each day are taken from `daily_geometry.csv` (β = arcsin of the daily mean of n · s over all orbit epochs), the single source of the daily β for all scripts.

## Interpretation

| k | Meaning |
|---|---|
| > 1 | right direction, change too small |
| ≈ 1 | the accelerometer confirms the change completely |
| 0.5 – 1 | right direction, change somewhat too large; residual smaller |
| 0 – 0.5 | right direction, change much too large; residual larger |
| ≈ 0 | no trace of the change in the residual |
| < 0 | change in the wrong direction |

ρ measures how much of the residual the change accounts for; k measures whether the change has the right size and sign. A large residual with k ≈ 1 is possible (e.g. drag errors in ε).

**Single vs. joint fit**: the changes of CERES-1h and ERA5 are similar (`corr_deltas` typically > 0.9). In the single fit, each model also picks up the part it shares with the other. Use the single k for "is the change of this input right?" and the joint k for "what does ERA5 add beyond CERES-1h?". With strongly correlated changes, the joint weights are uncertain; check their standard errors.

## Output

Below `OUT_DIR/<all|YYYY-MM>/scale_factor/`:

| File | Content |
|---|---|
| `scale_factor_<axis>.csv` | all daily values (columns below) |
| `scale_factor_<axis>_summary.txt` | identity check, number of days and eclipse-free days, medians per class, also printed |
| `scale_factor_<axis>.png`, `.pdf` | (a, b) k and (c, d) ρ against \|β\| for CERES-1h and ERA5, daily values and medians per class (plotted at the median \|β\| of the class); lines at k = 1, k = 0.5, k = 0 and the eclipse threshold arcsin(R/r) at the median orbit radius |

CSV columns (accelerations in nm/s², changes in %):

| Column | Content |
|---|---|
| `day`, `beta`, `abs_beta`, `declination`, `radius` | geometry of the day from `daily_geometry.csv` (deg, m) |
| `eclipse` | 1 if the orbit has eclipses on that day (cylindrical shadow, \|sin β\| < R/r) |
| `rms_r0` | RMS of the residual with the climatology |
| `corr_deltas` | correlation of the two changes |
| `k_<m>`, `k_se_<m>`, `rho_<m>` | single fit |
| `kjoint_<m>`, `kjoint_se_<m>` | joint fit |
| `..._masked` | the same without eclipse transitions |
| `rms_delta_<m>` | RMS of the change |
| `change_<m>`, `change_pred_<m>` | relative change of the residual RMS, computed directly and from k |

Summary classes: |β| 0–20, 20–40, 40–60, then the days with |β| ≥ 60° split by the eclipse flag into eclipsed (`>=60 ecl.`) and eclipse-free days. The eclipse threshold arcsin(R/r) is 68.8–69.1° over Sep 2025 – Aug 2026, so a fixed |β| edge does not separate eclipsed and eclipse-free days.

## Configuration

| Constant | Default | Meaning |
|---|---|---|
| `MODELS` | CERES-1h, ERA5-1h | hourly inputs |
| `REFERENCE` | CERES-clim | baseline |
| `MASK_DEG` | 5.0 | half width of the masked eclipse transitions [deg of u], about 80 s |
| `BETA_BINS` | 0, 20, 40, 60 | \|β\| classes below 60° for summary and figure; above, eclipsed and eclipse-free days |

Paths, high-pass and file names come from `compare_erp.py`; orbit reading, u and u_sun, shadow geometry, `R_EARTH` and the path of `daily_geometry.csv` (`GEOMETRY_CSV`) from `argument_of_latitude.py`, which takes the orbit directory and Sun ephemeris from `beta_angle.py`.

## Check after running

The first line of the summary must be close to zero, otherwise the residuals do not match those of `compare_erp.py`:

```
identity check: max |change - change_pred| = 4.97e-14 %
days: 327, eclipse-free: 25
```

The number of eclipse-free days must agree with `beta_improvement.py` (25 for Sep 2025 – Aug 2026). The column `change_<m>` should also agree with the daily change in `improvement_vs_beta_z.csv` (same days, same filter windows from the full run).
