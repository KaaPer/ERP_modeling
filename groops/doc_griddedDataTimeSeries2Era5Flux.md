# GriddedDataTimeSeries2Era5Flux (GROOPS program)

Converts ERA5 hourly accumulated TOA radiation into reflected shortwave and emitted longwave flux files for the GROOPS radiation pressure model. Source: `source/programs/griddedData/griddedDataTimeSeries2Era5Flux.cpp`. A line-by-line explanation of the code is in [griddedDataTimeSeries2Era5Flux.md](griddedDataTimeSeries2Era5Flux.md).

## Processing chain

```
ERA5 netCDF (download_era5.py)
  -> NetCdf2GriddedDataTimeSeries      raw GriddedDataTimeSeries, 0.25 deg, spline degree 1, 3 columns
  -> GriddedDataTimeSeries2Era5Flux    SW and LW files, 1 deg, 30 km, spline degree 0
  -> radiationPressure                 inputfileShortwaveFluxTimeSeries / inputfileLongwaveFluxTimeSeries
```

## Configuration

```xml
<GriddedDataTimeSeries2Era5Flux>
    <outputfileShortwaveFlux>{DataDir}/reanalysis-era5-single-levels_tisr-tsr-ttr_<tag>_sw.dat</outputfileShortwaveFlux>
    <outputfileLongwaveFlux>{DataDir}/reanalysis-era5-single-levels_tisr-tsr-ttr_<tag>_lw.dat</outputfileLongwaveFlux>
    <inputfileGriddedDataTimeSeries>{DataDir}/reanalysis-era5-single-levels_tisr-tsr-ttr_<tag>.dat</inputfileGriddedDataTimeSeries>
    <columnTisr>0</columnTisr>
    <columnTsr>1</columnTsr>
    <columnTtr>2</columnTtr>
    <accumulationInterval>3600</accumulationInterval>
    <inputResolution>0.25</inputResolution>
    <resolution>1.0</resolution>
    <height>30000</height>
</GriddedDataTimeSeries2Era5Flux>
```

| Element | Default | Meaning |
|---|---|---|
| `outputfileShortwaveFlux` | | reflected SW flux [W/m²] |
| `outputfileLongwaveFlux` | | emitted LW flux [W/m²] |
| `inputfileGriddedDataTimeSeries` | | raw file from `NetCdf2GriddedDataTimeSeries` |
| `columnTisr`, `columnTsr`, `columnTtr` | 0, 1, 2 | data columns; must match the order of `variableNameData` in the import |
| `accumulationInterval` | 3600 | [s] accumulation period |
| `inputResolution` | 0.25 | [deg] grid spacing of the input (native ERA5) |
| `resolution` | 1.0 | [deg] cell size of the output grid; must divide 180 |
| `height` | 30000 | [m] ellipsoidal height of the output points |

The preceding import:

```xml
<NetCdf2GriddedDataTimeSeries>
    <outputfileGriddedDataTimeSeries>{DataDir}/..._<tag>.dat</outputfileGriddedDataTimeSeries>
    <inputfileNetCdf>{era5DataDir}/..._<tag>.nc</inputfileNetCdf>
    <variableNameLongitude>longitude</variableNameLongitude>
    <variableNameLatitude>latitude</variableNameLatitude>
    <variableNameTime>valid_time</variableNameTime>
    <variableNameData>tisr</variableNameData>
    <variableNameData>tsr</variableNameData>
    <variableNameData>ttr</variableNameData>
</NetCdf2GriddedDataTimeSeries>
```

Write the raw file as binary `.dat` (a month at 0.25° is about 19 GB). Writing takes ~45 min per month, single-threaded.

## What it does

| Step | Detail |
|---|---|
| Fluxes | SW = (tisr − tsr) / Δt, LW = −ttr / Δt (ttr is downward positive, i.e. negative) |
| Time | input: spline degree 1, epochs at `valid_time` (end of the accumulation hour); output: spline degree 0, epochs are interval boundaries, one epoch added at `valid_time₀ − Δt`; N fields → N+1 epochs |
| Checks | input spline degree 1, columns exist, epochs continuous with spacing Δt (aborts at gaps) |
| Grid | area-weighted (overlap on the unit sphere) averaging from 0.25° point-registered to 1° cell-centered, −179.5…179.5°, north → south, identical to the CERES files in GROOPS |
| Height | output points at `height` above WGS84 |
| Sanity check | logs area-weighted global means (expected: SW ~90–100, LW ~240–250 W/m²) and warns about empty cells |

## Output

Two GriddedDataTimeSeries files (~0.7 GB per month each): spline degree 0, one column, 64,800 points. Use in `radiationPressure` with `inputfileAlbedoTimeSeries` empty (albedo and SW flux are mutually exclusive). Coverage: from the first `valid_time` minus one hour to the last `valid_time`; with `download_era5.py` that is exactly the month, from 00:00 on the first day to 00:00 on the first day of the next month.

Delete the raw 0.25° `.dat` once both output files exist.