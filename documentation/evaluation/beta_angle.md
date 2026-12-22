# beta_angle.py

Computes the beta angle of GRACE-FO 1 over a period from the ITSG reduced-dynamic orbits, as an overview of the orbit geometry (yearly β figure). The script also serves as a module: `argument_of_latitude.py` imports its Sun ephemeris and orbit settings (see below).

The daily β used in the evaluation does not come from this script but from `daily_geometry.csv` (`python -m evaluation.argument_of_latitude --geometry`), where β is the daily mean over all orbit epochs. Here, β is taken from the first epoch of each sample day only.

## Background

The beta angle β is the angle between the Sun direction and the orbit plane:

```
β = arcsin(n · s)
n: orbit normal (position × velocity), unit vector, celestial frame
s: unit vector to the Sun
```

- **|β| small** (noon–midnight orbit): the satellite crosses the sunlit side at high solar elevation; reflected shortwave radiation dominates the ERP.
- **|β| large** (dawn–dusk orbit): the satellite flies near the terminator; reflected shortwave plays a minor role.

The script also gives the solar declination, as a measure of the season.

## Requirements

- Python 3.9+
- `numpy`, `matplotlib`, `tqdm`

## Usage

```bash
python -m evaluation.beta_angle                                         # 2026, every 2 days
python -m evaluation.beta_angle --start 2025-09-01 --end 2026-08-31 --step 3
```

| Argument | Default | Effect |
|---|---|---|
| `--start`, `--end` | 2026-01-01, 2026-12-31 | period |
| `--step` | 2 | days between samples |

β changes smoothly (≤ ~2° per day); a step of 2–3 days is sufficient for the overview.

## Input

Per sample day the first epoch of `GRACEFO-1_reducedDynamicOrbit_<date>.txt`:

- from `ORBIT_DIR` (`data_dir/Orbit`, see `config.json`) if the file exists,
- otherwise only the first lines are streamed from the ITSG server (no full download).

Days without an orbit are listed at the end.

## Sun position

Low-precision solar ephemeris (Astronomical Almanac), accuracy ~0.01°, in the mean equator and equinox of date. For β, the Sun direction is rotated to J2000 (IAU 1976 precession, ~0.4° since J2000), the frame of the orbits. The solar declination is taken in the frame of date (season).

## Output

`OUT_DIR` (`output_dir` in `config.json`):

| File | Content |
|---|---|
| `beta_angle_<start>_<end>.csv` | date, MJD, β [deg], solar declination [deg] per sample |
| `beta_angle_<start>_<end>.png` | β and solar declination over time (colours from `common/plot_style.py`), months in `EVALUATED` shaded grey; legend below the plot |

Console: monthly table with β min/max, mean |β| and mean declination:

```
month     beta min  beta max  |beta| mean  Sun decl.
2026-01      -72.0     -56.0         66.5      -20.6  <- Jan
2026-05      -43.0     -16.0         29.7       19.0  <- May
```

## Configuration

| Constant | Meaning |
|---|---|
| `BASE_URL`, `SATELLITE` | ITSG server and satellite |
| `ORBIT_DIR` | local orbit files, `data_dir/Orbit` from `config.json` |
| `OUT_DIR` | output folder, `output_dir` from `config.json` |
| `EVALUATED` | months to shade in the plot, `{"YYYY-MM": "label"}` |

## Use as a module

`argument_of_latitude.py` imports:

| Name | Use |
|---|---|
| `ORBIT_DIR`, `SATELLITE` | location and names of the orbit files |
| `sun_direction(mjd)` | Sun unit vector, mean equator and equinox of date; solar declination |
| `sun_direction_crf(mjd)` | Sun unit vector in the CRF (J2000); β and u_sun |

Changes to these names or to the ephemeris therefore also apply to `argument_of_latitude.py` and to `daily_geometry.csv`.
