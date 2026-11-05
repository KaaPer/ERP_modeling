# beta_angle.py

Computes the beta angle of GRACE-FO 1 over a period from the ITSG reduced-dynamic orbits, to classify months by orbit geometry.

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
python beta_angle.py                                         # 2026, every 2 days
python beta_angle.py --start 2025-09-01 --end 2026-08-31 --step 3
```

| Argument | Default | Effect |
|---|---|---|
| `--start`, `--end` | 2026-01-01, 2026-12-31 | period |
| `--step` | 2 | days between samples |

β changes smoothly (≤ ~1.5° per day); a step of 2–3 days is sufficient, also for `plot_beta_improvement.py`, which interpolates to daily values.

## Input

Per sample day the first epoch of `GRACEFO-1_reducedDynamicOrbit_<date>.txt`:

- from `ORBIT_DIR` (`~/Masterarbeit-Data/Orbit`) if the file exists,
- otherwise only the first lines are streamed from the ITSG server (no full download).

Days without an orbit are listed at the end.

## Sun position

Low-precision solar ephemeris (Astronomical Almanac), accuracy ~0.01°. The difference between the mean-of-date frame of this formula and the celestial frame of the orbits (~0.4° precession since J2000) is irrelevant for classifying months.

## Output

`OUT_DIR` (`~/Masterarbeit/Masterarbeit/Plots`):

| File | Content |
|---|---|
| `beta_angle_<start>_<end>.csv` | date, MJD, β [deg], solar declination [deg] per sample |
| `beta_angle_<start>_<end>.png` | β and solar declination over time; months in `EVALUATED` shaded |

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
| `ORBIT_DIR` | local orbit files |
| `OUT_DIR` | output folder |
| `EVALUATED` | months to shade in the plot, `{"YYYY-MM": "label"}` |
