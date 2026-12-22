# GROOPS Program GriddedDataTimeSeries2Era5Flux – Line-by-Line Explanation

Source: `source/programs/griddedData/griddedDataTimeSeries2Era5Flux.cpp`

Converts ERA5 hourly accumulated top-of-atmosphere radiation into reflected shortwave and emitted longwave flux files for the radiation pressure model (`inputfileShortwaveFluxTimeSeries`, `inputfileLongwaveFluxTimeSeries`).

## Context

Processing chain:

1. ERA5 netCDF (`tisr`, `tsr`, `ttr`, hourly accumulations in J/m², 0.25° grid)
2. `NetCdf2GriddedDataTimeSeries` → raw GriddedDataTimeSeries (spline degree 1, epochs at `valid_time`, 3 columns)
3. **`GriddedDataTimeSeries2Era5Flux`** → two GriddedDataTimeSeries (spline degree 0, 1° grid at 30 km height, 1 column each, W/m²)
4. `radiationPressure` in `miscAccelerations`

Conventions used below:

- **ERA5 time tagging**: each accumulation is tagged at the **end** of its hour (`valid_time` 01:00 = 00:00–01:00).
- **Spline degree 0**: one constant value per interval; N nodes need N+1 epochs (interval boundaries).
- **Unit-sphere areas**: GriddedData stores cell areas as solid angles; the model multiplies them by r².
- **Output grid**: identical to the CERES files shipped with GROOPS (1° cell-centered, −179.5…179.5°, 89.5…−89.5°, 30 km ellipsoidal height).

---

## Docstring and includes

```cpp
#define DOCSTRING docstring
static const char *docstring = R"( ... )";
```

**What:** LaTeX documentation of the program.

**Why:** ends up in the GROOPS manual and as help text in the GUI. `#define DOCSTRING` tells the program registration where to find it.

---

```cpp
#include "programs/program.h"
#include "files/fileGriddedDataTimeSeries.h"
```

**What:** program framework (config, logging, registration) and the GriddedDataTimeSeries reader/writer.

**Why:** `InFileGriddedDataTimeSeries` and `writeFileGriddedDataTimeSeries` do all file I/O, so the program never touches the file format directly.

---

## Class and registration

```cpp
class GriddedDataTimeSeries2Era5Flux
{
  struct Contribution
  {
    UInt   index;  // output cell
    Double weight; // overlap area on unit sphere
  };

public:
  void run(Config &config, Parallel::CommunicatorPtr comm);
};
```

**What:** the program class with one public function `run()` and a private helper struct.

**Why:** every GROOPS program is a class with `run()`. `Contribution` describes how much of one input cell falls into one output cell; a list of these per input cell is the regridding table.

---

```cpp
GROOPS_REGISTER_PROGRAM(GriddedDataTimeSeries2Era5Flux, SINGLEPROCESS, "Convert ERA5 accumulated TOA radiation to shortwave/longwave flux", Grid, TimeSeries)
```

**What:** registers the class as a program.

**Why:** makes it available under its name in XML configs and the GUI. `SINGLEPROCESS` means it runs on one process only (the input file is read sequentially). `Grid` and `TimeSeries` are the tags under which it appears in the program list.

---

## Reading the config

```cpp
FileName fileNameOutSw, fileNameOutLw, fileNameIn;
UInt     columnTisr, columnTsr, columnTtr;
Double   accumulation, inputResolution, resolution, height;
```

**What:** local variables for all options.

**Why:** filled by `readConfig` below; only needed inside `run()`.

---

```cpp
readConfig(config, "outputfileShortwaveFlux",        fileNameOutSw,   Config::MUSTSET, "",      "reflected shortwave flux [W/m^2]");
readConfig(config, "outputfileLongwaveFlux",         fileNameOutLw,   Config::MUSTSET, "",      "emitted longwave flux [W/m^2]");
readConfig(config, "inputfileGriddedDataTimeSeries", fileNameIn,      Config::MUSTSET, "",      "ERA5 accumulations [J/m^2]");
```

**What:** the three files, all mandatory.

**Why:** without input or outputs the program has nothing to do, so `MUSTSET` makes the GUI and config check enforce them.

---

```cpp
readConfig(config, "columnTisr", columnTisr, Config::DEFAULT, "0", "...");
readConfig(config, "columnTsr",  columnTsr,  Config::DEFAULT, "1", "...");
readConfig(config, "columnTtr",  columnTtr,  Config::DEFAULT, "2", "...");
```

**What:** which data column holds which ERA5 variable.

**Why:** `NetCdf2GriddedDataTimeSeries` writes the variables in the order given in `variableNameData`. The defaults match `tisr`, `tsr`, `ttr` in that order; other orders can be adapted here instead of recreating the file.

---

```cpp
readConfig(config, "accumulationInterval", accumulation,    Config::DEFAULT, "3600",  "...");
readConfig(config, "inputResolution",      inputResolution, Config::DEFAULT, "0.25",  "...");
readConfig(config, "resolution",           resolution,      Config::DEFAULT, "1.0",   "...");
readConfig(config, "height",               height,          Config::DEFAULT, "30000", "...");
```

**What:** accumulation period, input grid spacing, output cell size and output point height.

**Why:**
- `accumulationInterval` converts J/m² to W/m² and defines the expected epoch spacing.
- `inputResolution` defines the cell bounds of each input point for area-weighted regridding.
- `resolution` = 1° and `height` = 30 km reproduce the CERES grid, so ERA5 and CERES runs differ only in the data, not the geometry.

---

```cpp
if(isCreateSchema(config)) return;
```

**What:** exits early in schema mode (`groops --xsd`).

**Why:** in that mode GROOPS only collects the `readConfig` calls to build the XML schema; no files must be opened.

---

## Reading and checking the input

```cpp
InFileGriddedDataTimeSeries fileIn(fileNameIn);
const GriddedData        gridIn  = fileIn.grid();
const std::vector<Time> &timesIn = fileIn.times();
```

**What:** opens the raw file and gets its grid and epochs.

**Why:** only the header is read here; the data nodes are read one by one later, so memory stays small even for many epochs. `timesIn` is a reference to avoid copying the epoch list.

---

```cpp
if(fileIn.splineDegree() != 1)
  throw(Exception("expected spline degree 1 (one node per epoch), got "+fileIn.splineDegree()%"%i"s));
```

**What:** requires spline degree 1.

**Why:** with degree 1, node k belongs exactly to epoch k, which is how `NetCdf2GriddedDataTimeSeries` writes one field per `valid_time`. Any other degree would break the mapping node ↔ accumulation interval used below.

---

```cpp
if(std::max({columnTisr, columnTsr, columnTtr}) >= fileIn.dataCount())
  throw(Exception("data column index exceeds data count "+fileIn.dataCount()%"%i"s));
```

**What:** checks that the configured columns exist.

**Why:** fails early with a clear message instead of a bounds error inside the loop.

---

```cpp
for(UInt i=1; i<timesIn.size(); i++)
  if(std::fabs((timesIn.at(i)-timesIn.at(i-1)).seconds() - accumulation) > 1e-3)
    throw(Exception("epochs must be continuous with spacing accumulationInterval, gap at "+timesIn.at(i).dateTimeStr()));
```

**What:** checks that consecutive epochs are exactly one accumulation interval apart.

**Why:** spline degree 0 assumes adjacent intervals with no gaps. A missing hour would silently stretch the previous value over two hours; a duplicate or wrong spacing would mix intervals. The 1 ms tolerance absorbs floating-point noise in the time representation.

```cpp
if(std::fabs(180./resolution - std::round(180./resolution)) > 1e-9)
  throw(Exception("resolution must divide 180 degrees"));
```

**What:** checks that the output resolution divides 180° evenly (e.g. 0.25°, 0.5°, 1°, 2°).

**Why:** the row and column counts are rounded from 180/resolution and 360/resolution. For a resolution like 0.7°, the grid would end short of the south pole and the dateline, the total area would no longer be 4π, and input cells near the edges would be assigned to wrong rows. Since 360 = 2 · 180, checking 180 also covers the longitude direction.

---

## Output grid

```cpp
const UInt rows = static_cast<UInt>(std::round(180./resolution));
const UInt cols = static_cast<UInt>(std::round(360./resolution));
```

**What:** number of latitude rows and longitude columns.

**Why:** 180 × 360 for 1°. `std::round` avoids off-by-one errors from floating-point division.

---

```cpp
GriddedData gridOut;
gridOut.ellipsoid = gridIn.ellipsoid;
```

**What:** creates the output grid with the same ellipsoid as the input.

**Why:** both grids must use the same ellipsoid so that ellipsoidal coordinates mean the same thing (WGS84 from the netCDF conversion).

---

```cpp
for(UInt i=0; i<rows; i++)
{
  const Double phiTop = 90.-i*resolution;
  const Double phiBot = phiTop-resolution;
  const Double area   = DEG2RAD*resolution * (std::sin(DEG2RAD*phiTop)-std::sin(DEG2RAD*phiBot));
```

**What:** latitude bounds of row i and its cell area on the unit sphere.

**Why:** rows run north to south like the CERES files. The area of a latitude/longitude cell on the unit sphere is Δλ · (sin φ_top − sin φ_bottom); this gives 2.658·10⁻⁶ at 89.5°, identical to CERES.

---

```cpp
  for(UInt k=0; k<cols; k++)
  {
    const Double lambda = -180.+(k+0.5)*resolution;
    gridOut.points.push_back(gridOut.ellipsoid(Angle(DEG2RAD*lambda), Angle(DEG2RAD*(phiTop-0.5*resolution)), height));
    gridOut.areas.push_back(area);
  }
}
```

**What:** cell-centered points from −179.5° to 179.5°, converted from ellipsoidal coordinates (L, B, h) to Cartesian.

**Why:** the model works with Cartesian positions. The point sits at the cell center at `height` (30 km), matching the CERES reference surface. All cells of one row share the same area.

---

## Regridding table

```cpp
std::vector<std::vector<Contribution>> contributions(gridIn.points.size());
```

**What:** one list of (output cell, weight) per input point.

**Why:** the grid geometry is the same for every epoch, so the overlaps are computed once and reused. Each 0.25° cell touches at most 2 × 2 output cells, so the table stays small (about 4 million entries).

---

```cpp
Angle L, B;
Double h;
gridIn.ellipsoid(gridIn.points.at(idx), L, B, h);
const Double lambda = std::round(RAD2DEG*L/inputResolution)*inputResolution;
const Double phi    = std::round(RAD2DEG*B/inputResolution)*inputResolution;
```

**What:** converts the input point back to longitude and latitude, rounded to the input grid.

**Why:** GriddedData only stores Cartesian points. Rounding removes tiny numerical deviations from the back-and-forth conversion, so cell bounds land exactly on the 0.25° raster.

---

```cpp
const Double phiTop = std::min( 90., phi+0.5*inputResolution);
const Double phiBot = std::max(-90., phi-0.5*inputResolution);
```

**What:** latitude bounds of the input cell, clipped at the poles.

**Why:** ERA5 values are point-registered (cell centered on the point). The pole rows at ±90° get half cells (±90° to ±89.875°) instead of the zero area `NetCdf2GriddedDataTimeSeries` assigned.

---

```cpp
Double lamWest = lambda-0.5*inputResolution;
lamWest -= 360.*std::floor((lamWest+180.)/360.); // -> [-180, 180)
const Double lamEast = lamWest+inputResolution;  // may exceed 180 -> wraps
```

**What:** western and eastern longitude bounds, with the western bound moved into [−180°, 180°).

**Why:** ERA5 longitudes run 0…359.75°, the output grid −180…180°. Normalising only the western bound keeps the cell contiguous; a cell crossing 180° is handled by the column index wrapping below.

---

```cpp
const UInt iStart = static_cast<UInt>(std::max(0., std::floor((90.-phiTop)/resolution)));
const UInt iEnd   = std::min(rows-1, static_cast<UInt>(std::floor((90.-phiBot)/resolution)));
const UInt kStart = static_cast<UInt>(std::floor((lamWest+180.)/resolution));
const UInt kEnd   = static_cast<UInt>(std::floor((lamEast+180.)/resolution));
```

**What:** range of output rows and columns the input cell can touch.

**Why:** limits the overlap test to the 1–2 candidate rows and columns instead of looping over all 64,800 output cells. `iEnd` is clamped because the south pole bound would otherwise index one row too far.

---

```cpp
const Double dSinPhi = std::sin(DEG2RAD*std::min(phiTop, rowTop)) - std::sin(DEG2RAD*std::max(phiBot, rowBot));
if(dSinPhi <= 0)
  continue;
```

**What:** latitude overlap between input cell and output row, as a difference of sines.

**Why:** together with the longitude overlap this gives the exact overlap area on the unit sphere. Non-positive values mean no overlap (e.g. the cell only touches the row boundary).

---

```cpp
const Double colWest = -180.+k*resolution;
const Double dLambda  = std::min(lamEast, colWest+resolution) - std::max(lamWest, colWest);
if(dLambda <= 0)
  continue;
contributions.at(idx).push_back({i*cols + (k%cols), DEG2RAD*dLambda*dSinPhi});
```

**What:** longitude overlap with output column k, then stores the output cell index and overlap area.

**Why:** `k%cols` wraps column 360 back to column 0, which handles cells crossing 180°. The weight is the overlap area, so input points on a 1° boundary (e.g. at 89.0°) are split half/half between the neighbouring output cells. This is what makes the averaging area-conserving.

---

## Converting epoch by epoch

```cpp
const UInt nodeCount = fileIn.nodeCount();
std::vector<Matrix> dataSw(nodeCount), dataLw(nodeCount);
UInt   emptyCells = 0;
Double meanSw = 0, meanLw = 0;
const Double totalArea = std::accumulate(gridOut.areas.begin(), gridOut.areas.end(), 0.);
```

**What:** output containers (one matrix per node), counters for the sanity check, and the total area (4π).

**Why:** `writeFileGriddedDataTimeSeries` expects all nodes in memory. At 1° that is only 64,800 values per node and file.

---

```cpp
for(UInt idNode=0; idNode<nodeCount; idNode++)
{
  const Matrix in = fileIn.data(idNode);
```

**What:** reads one node: all input points × all data columns of one hour.

**Why:** reading node by node in increasing order is sequential file access, the efficient case for `InFileGriddedDataTimeSeries`.

---

```cpp
  Vector sumSw(gridOut.points.size()), sumLw(gridOut.points.size());
  Vector weightSw(gridOut.points.size()), weightLw(gridOut.points.size());
```

**What:** weighted sums and sum of weights per output cell, initialised to zero.

**Why:** the area-weighted mean is computed as Σ(w·value) / Σw. Separate weights for SW and LW allow skipping invalid values in only one of them.

---

```cpp
  for(UInt idx=0; idx<in.rows(); idx++)
  {
    const Double valueSw = (in(idx, columnTisr) - in(idx, columnTsr))/accumulation;
    const Double valueLw = -in(idx, columnTtr)/accumulation;
```

**What:** converts the accumulations of one input point into fluxes.

**Why:**
- Reflected SW = incident − net = `tisr − tsr`.
- Emitted LW = `−ttr`, because ERA5's net thermal radiation is downward positive and therefore negative.
- Dividing by the accumulation interval turns J/m² into W/m², the mean flux over the hour.

The conversion is done before averaging; since both steps are linear, the order doesn't matter, but this way each value is computed only once per input point.

---

```cpp
    for(const auto &c : contributions.at(idx))
    {
      if(std::isfinite(valueSw)) {sumSw(c.index) += c.weight*valueSw; weightSw(c.index) += c.weight;}
      if(std::isfinite(valueLw)) {sumLw(c.index) += c.weight*valueLw; weightLw(c.index) += c.weight;}
    }
  }
```

**What:** distributes the input value to its output cells with the precomputed weights.

**Why:** `std::isfinite` skips NaN (`_FillValue` in the netCDF) so missing values reduce the weight instead of contaminating the mean.

---

```cpp
  dataSw.at(idNode) = Matrix(gridOut.points.size(), 1);
  dataLw.at(idNode) = Matrix(gridOut.points.size(), 1);
  for(UInt i=0; i<gridOut.points.size(); i++)
  {
    if((weightSw(i) <= 0) || (weightLw(i) <= 0))
      emptyCells++;
    dataSw.at(idNode)(i, 0) = (weightSw(i) > 0) ? sumSw(i)/weightSw(i) : 0.;
    dataLw.at(idNode)(i, 0) = (weightLw(i) > 0) ? sumLw(i)/weightLw(i) : 0.;
```

**What:** area-weighted mean per output cell, one column per file.

**Why:** the radiation pressure model reads each file into a `Vector`, so exactly one column is required. Cells without valid input are set to 0 instead of NaN (which would propagate into the accelerations) and counted for a warning.

---

```cpp
    meanSw += gridOut.areas.at(i)*dataSw.at(idNode)(i, 0);
    meanLw += gridOut.areas.at(i)*dataLw.at(idNode)(i, 0);
  }
```

**What:** accumulates area-weighted sums for the global means.

**Why:** a cheap plausibility check of units, signs and column order.

---

```cpp
  if((idNode+1)%24 == 0 || idNode+1 == nodeCount)
    logInfo<<"  "<<idNode+1<<" of "<<nodeCount<<" epochs"<<Log::endl;
}
```

**What:** progress output once per day of data and at the end.

**Why:** long time series take a while; this shows the program is progressing without flooding the log.

---

## Sanity check

```cpp
logInfo<<"global mean reflected shortwave flux: "<<meanSw/totalArea/nodeCount<<" W/m^2"<<Log::endl;
logInfo<<"global mean emitted longwave flux:    "<<meanLw/totalArea/nodeCount<<" W/m^2"<<Log::endl;
if(emptyCells)
  logWarning<<emptyCells<<" output cells without valid input (set to 0)"<<Log::endl;
```

**What:** prints the global, time-averaged fluxes and warns about empty cells.

**Why:** expected values are about 90–100 W/m² (SW) and 240–250 W/m² (LW). Wrong signs, units (J/m² instead of W/m²) or swapped columns show up immediately. Test result for 2026-09-01: SW 91.6 W/m², LW 248.0 W/m².

---

## Epochs and writing

```cpp
std::vector<Time> timesOut;
timesOut.push_back(timesIn.front() - seconds2time(accumulation));
timesOut.insert(timesOut.end(), timesIn.begin(), timesIn.end());
```

**What:** builds the interval boundaries: one extra epoch one hour before the first `valid_time`, followed by all `valid_time`s.

**Why:** with spline degree 0, node k is valid from `timesOut[k]` to `timesOut[k+1]`. Since ERA5 tags at the end of the hour, the first interval starts one accumulation period before the first `valid_time`. This gives N+1 epochs for N nodes, as the file format requires.

Example (one hour): `valid_time` = Sep 1 00:00 → epochs Aug 31 23:00 and Sep 1 00:00, one node.

---

```cpp
writeFileGriddedDataTimeSeries(fileNameOutSw, 0, timesOut, gridOut, dataSw);
writeFileGriddedDataTimeSeries(fileNameOutLw, 0, timesOut, gridOut, dataLw);
```

**What:** writes both files with spline degree 0 on the same grid.

**Why:** `writeFileGriddedDataTimeSeries` checks `times.size() + splineDegree == data.size() + 1`, i.e. N+1 = N + 1 for degree 0. Using the same `gridOut` for both files satisfies the "same grid" requirement of the radiation pressure model by construction.

---

## Error handling

```cpp
catch(std::exception &e)
{
  GROOPS_RETHROW(e)
}
```

**What:** catches any exception, adds file and function name, and rethrows.

**Why:** standard GROOPS pattern; produces a readable error trace in the log.

---

## Summary

The program turns ERA5 hourly TOA accumulations into the two flux inputs of the radiation pressure model:

- **Physics**: SW = (tisr − tsr)/Δt, LW = −ttr/Δt, as mean fluxes over each hour.
- **Time**: spline degree 0 with interval boundaries, honouring ERA5's end-of-hour tagging; continuity is enforced.
- **Space**: area-conserving averaging from 0.25° to the 1° CERES grid at 30 km height, so ERA5 and CERES results are directly comparable.
- **Checks**: input format, column indices, gaps, empty cells, and global means as a plausibility test.