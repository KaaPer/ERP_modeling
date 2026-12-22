# ceres_to_groops.py

Converts CERES SYN1deg-1H top-of-atmosphere fluxes (netCDF from the CERES ordering tool) into two GROOPS GriddedDataTimeSeries files, reflected shortwave and emitted longwave flux, for the radiation pressure model.

## Requirements

- Python 3.9+
- `numpy`, `xarray`, `netCDF4`, `tqdm`
- `config.json` in the repository root; run from the repository root (`python -m groops.ceres_to_groops`)

## Input

CERES SYN1deg-1H (Edition 4.2), subset with the variables

| Variable | Content |
|---|---|
| `toa_sw_all_1h` | observed TOA shortwave flux, all-sky, hourly mean [W/m²] (upward, reflected) |
| `toa_lw_all_1h` | observed TOA longwave flux, all-sky, hourly mean [W/m²] (upward, emitted) |

on the 1° grid (`lon` 0.5…359.5°, `lat` ±89.5°), `time` in days since 2000-03-01, tagged at the **middle** of each hour. Files are read from `IN_DIR` (`data_dir/CERES`).

## Usage

```bash
python -m groops.ceres_to_groops CERES_SYN1deg-1H_Terra-Aqua-NOAA20_Ed4.2_Subset_20260301-20260331.nc
python -m groops.ceres_to_groops                      # files from INPUT_FILES in the script
```

Several file names on the command line are concatenated in time into one output. For one output per month, run the script once per file; months can run in parallel:

```bash
for m in 20260301-20260331 20260601-20260630; do
    python -m groops.ceres_to_groops CERES_SYN1deg-1H_Terra-Aqua-NOAA20_Ed4.2_Subset_$m.nc > ceres_$m.log 2>&1 &
done
wait; grep covers ceres_*.log
```

## Processing

1. **Time**: CERES stores `time` as float32 (resolution ~1 min at 2026). The values are snapped to exact half hours in float64; the series must be continuous hourly, otherwise the script stops and names the node.
2. **Interval boundaries**: CERES tags the middle of the hour, so the boundaries are time − 30 min, plus the last time + 30 min (N hourly means → N+1 epochs, spline degree 0).
3. **Grid**: longitudes shifted to −179.5…179.5°, rows sorted north → south. Same order as the CERES climatology in GROOPS and the ERA5 files from `GriddedDataTimeSeries2Era5Flux`.
4. **Points** at 30 km ellipsoidal height (WGS84), **areas** on the unit sphere: Δλ · (sin φ_top − sin φ_bottom).
5. **Fill values** (−999) and negative values → 0, counted and reported (the model cannot handle NaN).

## Output

`OUT_DIR` (`data_dir`, see `config.json`):

```
ceres-syn1deg-1h_sw_<YYYYMMDD>h00-<YYYYMMDD>h00.txt
ceres-syn1deg-1h_lw_<YYYYMMDD>h00-<YYYYMMDD>h00.txt
e.g. ceres-syn1deg-1h_sw_20260301h00-20260401h00.txt
```

GROOPS GriddedDataTimeSeries in text format: spline degree 0, one data column, 64,800 points. Each text file is about 1.3 GB.

Console output per file: number of nodes and epochs, missing values, area-weighted global mean (plausible: SW ~95 W/m², LW ~240 W/m²) and the covered interval, e.g.

```
covers 2026-03-01_00-00-00 ... 2026-04-01_00-00-00
```

## Next step

Convert to binary with GROOPS `FileConvert` (`.txt` → `.dat`), then delete the text files. The `.dat` files go into `radiationPressure`:

```xml
<inputfileShortwaveFluxTimeSeries>{DataDir}/ceres-syn1deg-1h_sw_20260301h00-20260401h00.dat</inputfileShortwaveFluxTimeSeries>
<inputfileLongwaveFluxTimeSeries>{DataDir}/ceres-syn1deg-1h_lw_20260301h00-20260401h00.dat</inputfileLongwaveFluxTimeSeries>
```

(`inputfileAlbedoTimeSeries` empty.) The files cover exactly the month without margin; daily arcs within the month (including both midnights) are fully covered.

## Configuration

| Constant | Meaning |
|---|---|
| `IN_DIR` | folder of the CERES netCDF files (`data_dir/CERES`, from `config.json`) |
| `OUT_DIR` | output folder (`data_dir`, from `config.json`) |
| `INPUT_FILES` | default input if no file names are given |
| `VARIABLES` | output name → CERES variable |
| `HEIGHT` | ellipsoidal height of the grid points (30,000 m) |
| `ELLIPSOID_A`, `ELLIPSOID_B` | WGS84 |
