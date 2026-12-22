# Integrating ERA5 TOA Radiation into the GROOPS Earth Radiation Pressure Model

2026-10-13 · Alexander Pamler

## Goal and overview

The GROOPS Earth radiation pressure (ERP) model can now use ERA5 hourly top-of-atmosphere (TOA) fluxes directly, without converting them to albedo. Two pieces were added: a new optional input `inputfileShortwaveFluxTimeSeries` in `MiscAccelerationsRadiationPressure`, and a new program `GriddedDataTimeSeries2Era5Flux` that turns ERA5 accumulations into model-ready flux files.

The ERA5 inputs are written in the same format, on the same grid and at the same reference height as the CERES files shipped with GROOPS. ERA5 and CERES runs therefore differ only in the data, not in the geometry.

- Model change: reflected shortwave flux [W/m²] is used as the exitance of each grid cell, like the longwave flux already was.
- Data preparation: `NetCdf2GriddedDataTimeSeries` (existing) → `GriddedDataTimeSeries2Era5Flux` (new) → two GriddedDataTimeSeries files (SW, LW).
- Existing albedo-based configurations behave exactly as before.

## The ERP model as found in GROOPS

ERP is computed in `MiscAccelerationsRadiationPressure::acceleration()` by summing the radiation of every visible grid cell. The Earth is represented by a GriddedData grid (points + unit-sphere areas); the inputs are two GriddedDataTimeSeries: albedo (unitless) and longwave flux (W/m²). By default these are CERES SYN1deg monthly climatologies.

Per epoch and grid cell the model:

1. Rotates the cell position into the satellite frame (TRF → CRF → SRF).
2. Skips the cell if the satellite is below its horizon.
3. Computes the Lambertian transfer factor from cell to satellite.
4. Computes reflected shortwave from albedo and its own illumination geometry.
5. Computes emitted longwave directly from the flux input.
6. Passes both to `force()`, which applies the macro model surfaces (visible and infrared optical properties).

The transfer factor for a Lambertian cell with exitance M, area A, emission angle θ and distance d:

$$E = \frac{M \, A \cos\theta}{\pi \, d^2}$$

For longwave, M is the input flux. For shortwave, M is albedo × incident irradiance, where the incident irradiance is computed from the solar constant (1367 W/m² at 1 AU), the actual Sun distance and the solar zenith angle at the cell. Cells on the night side get no shortwave contribution.

The absorbed part of all radiation also feeds the thermal re-radiation (TRP) of the satellite, so changing the ERP input changes TRP slightly as well.

## Design decision: shortwave flux instead of albedo

ERA5 radiation is used as is: reflected shortwave flux enters the model directly as the cell exitance, bypassing the model's illumination geometry. The alternative, deriving albedo as (tisr − tsr)/tisr and letting the model re-apply its own illumination, was rejected because the goal is to use the reanalysis fluxes themselves, not a derived ratio.

What this implies:

- **New input, not a replacement.** The albedo path stays, so CERES configurations keep working and both inputs can be compared in the same build. Albedo and shortwave flux are mutually exclusive.
- **Same treatment as longwave.** The shortwave term becomes `f · M / c`, exactly like the existing longwave term.
- **Temporal resolution matters.** Without illumination geometry, the input itself must carry the day/night cycle. Hourly data (ERA5, CERES SYN1deg 1-hourly) is suitable; daily or monthly means are not, because they spread reflected light over the night side. For coarse data the albedo input remains the right choice.
- **Data source is open.** Any gridded upward TOA shortwave flux in W/m² can be used once converted to a GriddedDataTimeSeries.

## Code changes in MiscAccelerationsRadiationPressure

All changes are in `source/classes/miscAccelerations/miscAccelerationsRadiationPressure.h`; the albedo and longwave paths are untouched.

**Members.** A third flag and file object for the new input:

```cpp
Bool hasAlbedo, hasFlux, hasSwFlux;
InFileGriddedDataTimeSeries fileAlbedoTimeSeries, fileFluxTimeSeries, fileSwFluxTimeSeries;
```

**Config option.** Optional, empty by default, placed before `isCreateSchema` so it appears in the schema and GUI:

```cpp
readConfig(config, "inputfileShortwaveFluxTimeSeries", fileNameInSwFlux, Config::OPTIONAL, "",
           "GriddedDataTimeSeries of reflected shortwave flux values [W/m^2]");
```

**Loading.** The file is opened after albedo and longwave. Specifying it together with albedo throws `Albedo and shortwave flux are mutually exclusive`. The grid is checked against the already loaded one (same point count), so all ERP inputs must share one grid. Areas are converted from unit sphere to m² once, after all files are loaded.

**ERP loop.** The entry condition includes `hasSwFlux`, the data is read once per epoch, and the reflected term branches:

```cpp
if(hasSwFlux)
  eReflectivity = f * dataSwFlux(i)/LIGHT_VELOCITY;   // flux used directly
else if(hasAlbedo)
{
  ... // original albedo path with illumination geometry
}
```

**Documentation.** The class docstring describes both shortwave options, their exclusivity, the hourly-resolution requirement and the common-grid requirement. The schema was regenerated with `groops --xsd` so the GUI offers the new option under `radiationPressure`.

## Data preparation chain

ERA5 reaches the model in two GROOPS steps: a generic netCDF import, then an ERA5-specific conversion.

1. **ERA5 netCDF** with `tisr`, `tsr`, `ttr`: hourly accumulations in J/m² on the native 0.25° grid (721 × 1440 points), tagged at `valid_time`.
2. **`NetCdf2GriddedDataTimeSeries`** (existing): raw GriddedDataTimeSeries with spline degree 1, one node per `valid_time`, three data columns. Variable names must be set explicitly (`longitude`, `latitude`, `valid_time`; data `tisr`, `tsr`, `ttr` in that order).
3. **`GriddedDataTimeSeries2Era5Flux`** (new): unit conversion, time re-tagging and regridding; writes two files with one column each.
4. **`radiationPressure`**: `inputfileShortwaveFluxTimeSeries` = SW file, `inputfileLongwaveFluxTimeSeries` = LW file, albedo empty.

Why split it this way: the import reuses GROOPS' tested netCDF reader and file writer, and the existing GriddedData tools cannot do the required arithmetic, time re-tagging or area-weighted regridding on a time series. Keeping ERA5-specific logic in one small program leaves both the importer and the model generic. The raw intermediate file should be written as binary `.dat`; at 0.25° a single day is 24 × 1.04 million × 3 values.

## The program GriddedDataTimeSeries2Era5Flux

`source/programs/griddedData/griddedDataTimeSeries2Era5Flux.cpp` converts the raw ERA5 file into the two model inputs in one pass. It is registered as `SINGLEPROCESS` with tags Grid and TimeSeries.

1. **Check the input.** Spline degree must be 1, the configured columns must exist, and consecutive epochs must be exactly one accumulation interval apart. A gap or wrong spacing aborts with the offending epoch.
2. **Build the output grid.** Regular 1° cell-centered grid, north to south, at the configured ellipsoidal height, with unit-sphere areas Δλ · (sin φ_top − sin φ_bottom).
3. **Build the regridding table once.** For each input point, its cell bounds are intersected with the output cells; the overlap area on the unit sphere is stored as weight. Pole rows get half cells, longitudes wrap across 180°.
4. **Convert node by node.** Read one hour, compute SW and LW per input point, distribute with the weights, divide by the summed weights. NaN inputs are skipped; cells without valid input are set to 0 and reported.
5. **Sanity check.** Log the global, time-averaged SW and LW means and a warning for empty cells.
6. **Write.** Build the interval epochs and write both files with spline degree 0 on the same grid object.

The file format rule `times + splineDegree = nodes + 1` is checked by the GROOPS writer, so a wrong epoch count cannot slip through.

## Settings and their rationale

Every setting was chosen to match the ERA5 conventions on the input side and the CERES files shipped with GROOPS on the output side.

| Setting | Value | Why |
| --- | --- | --- |
| Reflected shortwave | (tisr − tsr) / Δt | Incident minus net is the upward (reflected) part at TOA. |
| Emitted longwave | −ttr / Δt | ERA5 net thermal radiation is downward positive, so its values are negative; the sign flip gives the outgoing flux. |
| `accumulationInterval` Δt | 3600 s | ERA5 hourly fields are accumulated over one hour; J/m² ÷ 3600 s = mean flux in W/m². |
| Time tagging | interval [valid_time − Δt, valid_time] | ERA5 tags each accumulation at the end of its hour. |
| Spline degree | 0 | The data are hourly means, so one constant value per interval is the faithful representation; N nodes need N+1 epochs. The CERES files use degree 0 too. |
| `resolution` | 1° cell-centered, −179.5…179.5°, 89.5…−89.5° | Identical to the CERES grid, enabling cell-by-cell comparison; reduces 1.04 million to 64,800 points, which keeps the per-epoch ERP loop affordable. |
| Regridding | area-weighted overlap | Conserves the radiated power; boundary points are split between neighbouring cells instead of being assigned to one. |
| `height` | 30,000 m above WGS84 | The CERES files in GROOPS use 30 km. Point radius enters distance, visibility and area (r²), so both inputs must share it; surface level instead would shrink the emitting area by about 1%. |
| Ellipsoid | WGS84 (from the netCDF import) | Same ellipsoid as the input grid, so ellipsoidal coordinates are consistent. |
| `columnTisr/Tsr/Ttr` | 0 / 1 / 2 | Matches the order of `variableNameData` in the import; set explicitly there so the order is guaranteed. |
| `inputResolution` | 0.25° | Native ERA5 grid; defines the input cell bounds. Only needs changing for data the CDS delivers on another grid. |

**Time coverage.** Because of the end-of-hour tagging, covering calendar day D (00:00–24:00) needs `valid_time` D 01:00 to D+1 00:00. One or two extra hours on each side give the orbit integrator margin; outside the file's time span the model throws.

## Verification

Both test runs produced files in the intended format with plausible global means.

| Run | Input | Output | Global mean SW | Global mean LW |
| --- | --- | --- | --- | --- |
| 1 hour | `valid_time` 2026-09-01 00:00 | 2 epochs, 1 node | 90.1 W/m² | 246.8 W/m² |
| 1 day | `valid_time` 2026-09-01 00:00–23:00 | 25 epochs, 24 nodes | 91.6 W/m² | 248.0 W/m² |

Checks against the files:

- **Header** `0  2  1 … 64800`: spline degree 0, 2 epochs, 1 column, 64,800 points, the same structure as `CERES_SYN1deg_albedo_climatology.dat` (`0  2413  1 … 64800`).
- **First point** −179.5° / 89.5°, height 30,000 m, unit area 2.65822·10⁻⁶, identical to the CERES grid.
- **Epochs** MJD 61283.9583 and 61284.0 (2026-08-31 23:00 and 2026-09-01 00:00), the exact accumulation interval of the first field.
- **Signs and units**: positive LW confirms −ttr; values near the known global means (about 100 W/m² SW, 240 W/m² LW) confirm the J/m² → W/m² conversion and the column order.
- **Coverage**: no empty-cell warnings; no gap errors over 24 hours.

The model change itself compiles and appears in the regenerated schema and GUI under radiationPressure.

## Limitations and next steps

The implementation is complete for ERA5 input; the open work is the force-level comparison against CERES.

- **Lambertian emission.** Each cell still radiates isotropically (the 1/π in the transfer factor). ERA5 provides no angular information; anisotropic reflection would need angular distribution models (e.g. from CERES) and a model change.
- **Grid check by point count only.** The model compares the number of points between ERP inputs, not their positions, and the last loaded file defines the grid. Inputs produced by `GriddedDataTimeSeries2Era5Flux` share one grid object by construction.
- **Hourly steps.** With spline degree 0 the fluxes jump at every full hour; the terminator moves about 15° per hour within each constant interval.
- **Coverage.** The model throws for epochs outside the file's time span; ERA5 must be requested with margin around the orbit arc.
- **Next step.** Run `SimulateAccelerometer` for a GRACE-FO arc (reduced dynamic orbit, attitude, GROOPS macro model) with only `radiationPressure`, `factorSolarRadiation` = 0 and `factorThermalRadiation` = 0, once with CERES and once with ERA5, and difference the accelerations.