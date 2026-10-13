# GROOPS Earth Radiation Pressure (ERP) – Change Log and Line-by-Line Explanation

Source: `source/classes/miscAccelerations/miscAccelerationsRadiationPressure.h`, class `MiscAccelerationsRadiationPressure`

## Change log

### 2026-10-13: Reflected shortwave flux as direct input

**Summary:** new optional input `inputfileShortwaveFluxTimeSeries`. A gridded time series of reflected shortwave flux [W/m²] (e.g. ERA5 or CERES SYN1deg hourly) is used directly as the exitance of each grid cell, without the model's illumination geometry. The existing albedo and longwave inputs are unchanged.

**Why:** the goal is to use reanalysis TOA fluxes as they are, not a derived albedo that the model then multiplies with its own illumination. The reflected shortwave term is therefore treated exactly like the longwave term already was: transfer factor × flux / c.

| Where | Change | Why |
| --- | --- | --- |
| Members | Added `hasSwFlux` and `fileSwFluxTimeSeries` | State and file object for the third input, analogous to albedo and longwave. |
| Constructor: config | Added `readConfig(... "inputfileShortwaveFluxTimeSeries" ..., Config::OPTIONAL, "", ...)` and the local `fileNameInSwFlux` | Optional and empty by default, so existing configs are unaffected. Placed before `isCreateSchema` so it appears in the schema and GUI. |
| Constructor: loading | New block that opens the file, throws if albedo is also given, checks the point count against the already loaded grid, and takes over points and areas | Albedo and shortwave flux describe the same quantity in two ways and must not be combined. All ERP inputs index the same grid cells, so the grids must match. The block sits before the unit-sphere-to-m² area conversion, so areas are scaled exactly once. |
| ERP block: entry condition | `hasSwFlux` added to `(hasAlbedo \|\| hasFlux \|\| hasSwFlux)` | The block must also run when only shortwave flux (and/or longwave) is given. |
| ERP block: data | `dataSwFlux` declared and read once per epoch | Same pattern as albedo and longwave: one read per epoch, indexed by cell. |
| ERP block: reflected term | New branch `if(hasSwFlux) eReflectivity = f * dataSwFlux(i)/LIGHT_VELOCITY;`, the albedo path moved to `else if(hasAlbedo)` | The flux already is the exitance M, so no solar constant, Sun distance or zenith angle is applied. |
| Docstring | Describes both shortwave inputs, their mutual exclusivity, the hourly-resolution requirement and the common grid; fixed `factorEarthRadation` → `factorEarthRadiation` | Users see the option and its constraints in the manual and GUI help. |
| Schema | Regenerated with `groops --xsd` | The GUI offers the new option under `radiationPressure`. |

**Usage constraint:** without illumination geometry, the input must resolve the day/night cycle. Hourly data is suitable; daily or monthly means are not, because they spread reflected light over the night side. For such data the albedo input remains the right choice.

**Compatibility:** configs without the new element behave exactly as before. Configs with both albedo and shortwave flux now fail with `Albedo and shortwave flux are mutually exclusive`.

---

## Full code: constructor (loading part)

```cpp
hasAlbedo = FALSE;
if(!fileNameInAlbedo.empty())
{
  fileAlbedoTimeSeries.open(fileNameInAlbedo);
  GriddedData grid = fileAlbedoTimeSeries.grid();
  points    = grid.points;
  areas     = grid.areas;
  hasAlbedo = TRUE;
}

hasFlux = FALSE;
if(!fileNameInFlux.empty())
{
  fileFluxTimeSeries.open(fileNameInFlux);
  GriddedData grid = fileFluxTimeSeries.grid();
  if(points.size() && (points.size() != grid.points.size()))  // grid is already set up from albedo file
    throw(Exception("Albedo and longwave flux must be given on same grid"));
  points  = grid.points;
  areas   = grid.areas;
  hasFlux = TRUE;
}

// NEW: reflected shortwave flux
hasSwFlux = FALSE;
if(!fileNameInSwFlux.empty())
{
  if(hasAlbedo)
    throw(Exception("Albedo and shortwave flux are mutually exclusive"));
  fileSwFluxTimeSeries.open(fileNameInSwFlux);
  GriddedData grid = fileSwFluxTimeSeries.grid();
  if(points.size() && (points.size() != grid.points.size()))
    throw(Exception("All ERP inputs must be given on same grid"));
  points    = grid.points;
  areas     = grid.areas;
  hasSwFlux = TRUE;
}

// convert area from unit sphere
for(UInt i=0; i<points.size(); i++)
  areas.at(i) *= std::pow(points.at(i).r(), 2);
```

## Full code: ERP block

```cpp
// Earth Radiation Pressure (ERP)
// ------------------------------
if((factorEarth || factorThermal) && (hasAlbedo || hasFlux || hasSwFlux))   // CHANGED
{
  Vector dataAlbedo, dataFlux, dataSwFlux;                                   // CHANGED
  if(hasAlbedo) dataAlbedo = fileAlbedoTimeSeries.data(time);
  if(hasFlux)   dataFlux   = fileFluxTimeSeries.data(time);
  if(hasSwFlux) dataSwFlux = fileSwFluxTimeSeries.data(time);               // NEW

  for(UInt i=0; i<points.size(); i++)
  {
    Vector3d posEarth             = rotSat.inverseRotate(rotEarth.inverseRotate(points.at(i))); // in SRF
    Vector3d directionEarthSat    = posSat-posEarth;
    const Double distanceEarthSat = directionEarthSat.normalize();

    // Cosine of angle of reflected radiation
    const Double cosReflexion = inner(directionEarthSat, normalize(posEarth));
    if(cosReflexion <= 0) // element visible?
      continue;
    const Double f = cosReflexion*areas.at(i)/(PI*distanceEarthSat*distanceEarthSat);

    // Reflected Irradiance
    Double eReflectivity = 0;
    if(hasSwFlux)                                                            // NEW
      eReflectivity = f * dataSwFlux(i)/LIGHT_VELOCITY;   // flux used directly
    else if(hasAlbedo)                                                       // CHANGED (was: if)
    {
      Vector3d directionSunEarth    = posEarth-posSun;
      const Double distanceSunEarth = directionSunEarth.normalize();
      const Double cosIncident      = -inner(directionSunEarth, normalize(posEarth)); // Cosine of angle of incident radiation
      if(cosIncident > 0)
        eReflectivity = f * dataAlbedo(i) * cosIncident * solarflux/LIGHT_VELOCITY * std::pow(AU/distanceSunEarth, 2);
    }

    // Emitted Irradiance
    Double eEmittance = 0;
    if(hasFlux)
      eEmittance = f * dataFlux(i)/LIGHT_VELOCITY;

    F += factorEarth * force(satellite, directionEarthSat, eReflectivity, eEmittance, absorbedPressure);
  }
} // if((factorEarth || factorThermal) && (hasAlbedo || hasFlux || hasSwFlux)
```

## Context

Frames used:

- **TRF**: Earth-fixed frame. The grid `points` are stored here.
- **CRF**: inertial frame. The satellite `position` and the Sun position from the ephemerides are given here.
- **SRF**: satellite body frame. The macro-model surface normals are defined here, so all directions are transformed into SRF.

Before the ERP block, the following are already computed in SRF: `posSat` (satellite position) and `posSun` (Sun position), both measured from Earth's centre. `F` already contains the SRP force.

---

## Line by line: constructor (new loading block)

### Shortwave flux flag

```cpp
hasSwFlux = FALSE;
if(!fileNameInSwFlux.empty())
{
```

**What:** the input is used only if a file name was given.

**Why:** `Config::OPTIONAL` with an empty default leaves the name empty when the element is missing from the XML, so existing configs skip this block.

> **New.** Same pattern as the albedo and longwave blocks.

---

### Mutual exclusivity

```cpp
if(hasAlbedo)
  throw(Exception("Albedo and shortwave flux are mutually exclusive"));
```

**What:** aborts if both albedo and shortwave flux are configured.

**Why:** both describe the reflected shortwave radiation. Using both would either double-count it or silently ignore one; an explicit error is clearer.

> **New.** Possible here because the albedo block runs first and has already set `hasAlbedo`.

---

### Opening the file and checking the grid

```cpp
fileSwFluxTimeSeries.open(fileNameInSwFlux);
GriddedData grid = fileSwFluxTimeSeries.grid();
if(points.size() && (points.size() != grid.points.size()))
  throw(Exception("All ERP inputs must be given on same grid"));
points    = grid.points;
areas     = grid.areas;
hasSwFlux = TRUE;
```

**What:** opens the file, compares its point count with the grid already loaded (if any), and takes over its points and areas.

**Why:** in the ERP loop, index `i` addresses the same cell in every input, so all inputs must share one grid. `points.size() &&` makes the check apply only when another file was loaded before; otherwise this file defines the grid.

> **New.** The check compares only the number of points, not their positions, and the last loaded file defines the grid (same as the existing longwave block). Inputs written by `GriddedDataTimeSeries2Era5Flux` share one grid object by construction, so this is safe in practice.

---

### Area conversion

```cpp
for(UInt i=0; i<points.size(); i++)
  areas.at(i) *= std::pow(points.at(i).r(), 2);
```

**What:** converts unit-sphere areas to m² using each point's radius.

**Why:** the transfer factor needs real areas.

> **Unchanged**, but the new loading block was placed before it, so the areas of a shortwave-only setup are converted exactly once.

---

## Line by line: ERP block

### Entry condition

```cpp
if((factorEarth || factorThermal) && (hasAlbedo || hasFlux || hasSwFlux))
```

**What:** runs the ERP block only if ERP or TRP is active *and* at least one input file is loaded.

**Why:** with both factors 0 or no data, there's nothing to compute, so it saves the expensive loop. `factorThermal` is included because TRP needs the Earth radiation the satellite absorbs, even if the ERP force itself is switched off.

> **Changed:** `|| hasSwFlux` added. Without it, a setup with only shortwave flux would skip the block entirely.

---

### Data containers

```cpp
Vector dataAlbedo, dataFlux, dataSwFlux;
```

**What:** declares empty vectors for this epoch's grid values.

**Why:** they're declared outside the `if`s so they're available in the loop below. They stay empty if the corresponding file isn't used.

> **Changed:** `dataSwFlux` added for the new input.

---

### Reading the data for this epoch

```cpp
if(hasAlbedo) dataAlbedo = fileAlbedoTimeSeries.data(time);
if(hasFlux)   dataFlux   = fileFluxTimeSeries.data(time);
if(hasSwFlux) dataSwFlux = fileSwFluxTimeSeries.data(time);
```

**What:** gets the albedo, longwave and shortwave values of all grid cells at the current epoch, interpolated in time by the file class.

**Why:** the data is read once per epoch, not once per cell. Entry `i` belongs to grid cell `i`. This is where the input data (CERES, ERA5, …) enters the model.

> **Changed:** third line added. With spline degree 0 files (as written for ERA5), `data(time)` returns the hourly mean of the interval containing `time`, without interpolation.

---

### Loop over grid cells

```cpp
for(UInt i=0; i<points.size(); i++)
```

**What:** loops over all grid cells.

**Why:** the Earth is discretised into cells, and the total ERP force is the sum of the contributions of all cells.

> Unchanged.

---

### Cell position in the satellite frame

```cpp
Vector3d posEarth = rotSat.inverseRotate(rotEarth.inverseRotate(points.at(i)));
```

**What:** transforms the cell position from the Earth-fixed frame (TRF) into the inertial frame (CRF), then into the satellite body frame (SRF).

**Why:** the grid is fixed to the rotating Earth, so its inertial position changes every epoch. The satellite surfaces are defined in SRF, so all directions must end up there to be compared with surface normals.

> Unchanged.

---

### Direction from cell to satellite

```cpp
Vector3d directionEarthSat = posSat-posEarth;
```

**What:** the vector from the cell to the satellite.

**Why:** this is the direction the radiation travels from this cell. `force()` needs it to determine which surfaces are hit and at what angle.

> Unchanged.

---

### Distance and unit direction

```cpp
const Double distanceEarthSat = directionEarthSat.normalize();
```

**What:** scales the vector to unit length and returns its original length.

**Why:** directions are needed as unit vectors for the angle computations. The distance is needed for the inverse-square falloff.

> Unchanged.

---

### Emission angle

```cpp
const Double cosReflexion = inner(directionEarthSat, normalize(posEarth));
```

**What:** the cosine of the angle between the cell's local vertical and the direction to the satellite, i.e. the satellite's zenith angle as seen from the cell.

**Why:** this is the emission angle. A Lambertian surface appears dimmer at low angles because its projected area is smaller. The local vertical is approximated by the radial direction `normalize(posEarth)`, a spherical approximation.

> Unchanged.

---

### Visibility check

```cpp
if(cosReflexion <= 0)
  continue;
```

**What:** skips the cell if the satellite is at or below its horizon.

**Why:** such a cell can't send radiation to the satellite. `continue` jumps directly to the next iteration. For a LEO satellite this excludes the large majority of cells.

> Unchanged.

---

### Geometric transfer factor

```cpp
const Double f = cosReflexion*areas.at(i)/(PI*distanceEarthSat*distanceEarthSat);
```

**What:** the geometric transfer factor from the cell to the satellite.

**Why:** for a Lambertian surface with exitance $M$ [W/m²], the irradiance at distance $d$ is

$$E = \frac{M \, A \cos\theta}{\pi \, d^2}$$

`f` is everything except $M$, so it can be reused for reflected and emitted radiation. The $1/\pi$ comes from the Lambertian assumption: the radiation is spread evenly over the hemisphere.

> Unchanged. The new shortwave input reuses `f` exactly like the longwave input.

---

### Reflected shortwave – initialisation

```cpp
Double eReflectivity = 0;
```

**What:** initialises the reflected shortwave pressure from this cell to 0.

**Why:** it stays 0 if there's no shortwave input or, on the albedo path, the cell is in darkness.

> Unchanged.

---

### Reflected shortwave – from flux

```cpp
if(hasSwFlux)
  eReflectivity = f * dataSwFlux(i)/LIGHT_VELOCITY;
```

**What:** the radiation pressure at the satellite from the reflected shortwave flux of this cell.

**Why:** the flux from the file already *is* the cell's exitance $M$ (W/m² leaving the cell), so only the transfer factor `f` and the division by $c$ are applied, exactly as for longwave. Day and night are contained in the data itself: night cells have zero reflected flux.

> **New.** This is the core of the change: no solar constant, Sun distance or zenith angle is applied, so reanalysis fluxes enter the model as they are. Requires hourly input to resolve the day/night cycle.

---

### Reflected shortwave – from albedo

```cpp
else if(hasAlbedo)
{
```

**What:** computes reflected sunlight from albedo only if no shortwave flux is given and albedo data is loaded.

**Why:** without that file, `dataAlbedo` is empty and must not be accessed.

> **Changed:** `if` → `else if`. The two shortwave inputs are mutually exclusive (enforced in the constructor), so only one branch can apply. The albedo path itself is unchanged.

---

### Direction from Sun to cell

```cpp
Vector3d directionSunEarth = posEarth-posSun;
```

**What:** the vector from the Sun to the cell.

**Why:** needed to determine how steeply sunlight hits the cell and how far the cell is from the Sun.

> Unchanged (albedo path only).

---

### Sun distance and unit direction

```cpp
const Double distanceSunEarth = directionSunEarth.normalize();
```

**What:** the unit direction plus the Sun-cell distance.

**Why:** the direction is for the angle, the distance for scaling the solar constant.

> Unchanged (albedo path only).

---

### Solar zenith angle

```cpp
const Double cosIncident = -inner(directionSunEarth, normalize(posEarth));
```

**What:** the cosine of the solar zenith angle at the cell.

**Why:** sunlight arriving at an angle spreads over a larger area, so the irradiance on the ground scales with $\cos\theta$. The minus sign is needed because `directionSunEarth` points *away* from the Sun, while the angle is measured toward the Sun.

> Unchanged (albedo path only).

---

### Day/night check

```cpp
if(cosIncident > 0)
```

**What:** continues only if the Sun is above the cell's horizon.

**Why:** a cell at night reflects no sunlight. This is also why albedo values at night don't matter.

> Unchanged (albedo path only).

---

### Reflected radiation pressure from albedo

```cpp
eReflectivity = f * dataAlbedo(i) * cosIncident * solarflux/LIGHT_VELOCITY * std::pow(AU/distanceSunEarth, 2);
```

**What:** the radiation pressure at the satellite from sunlight reflected by this cell.

**Why:** it's built in four steps:

- `solarflux · (AU/r)²` is the solar flux at the cell's actual Sun distance,
- `× cosIncident` is the flux on the horizontal ground,
- `× dataAlbedo(i)` is the reflected fraction, i.e. the cell's exitance $M$,
- `× f / c` is the irradiance at the satellite, converted to pressure [N/m²].

> Unchanged (albedo path only).

---

### Emitted longwave – initialisation

```cpp
Double eEmittance = 0;
```

**What:** initialises the emitted longwave pressure from this cell.

**Why:** it stays 0 if there's no longwave file.

> Unchanged.

---

### Emitted radiation pressure

```cpp
if(hasFlux)
  eEmittance = f * dataFlux(i)/LIGHT_VELOCITY;
```

**What:** the radiation pressure at the satellite from this cell's thermal emission.

**Why:** the longwave flux from the file already *is* the exitance $M$, so only the transfer factor `f` and the division by $c$ are needed. There's no Sun dependency, because Earth emits day and night.

> Unchanged. This term was the template for the new shortwave branch.

---

### Force from this cell

```cpp
F += factorEarth * force(satellite, directionEarthSat, eReflectivity, eEmittance, absorbedPressure);
```

**What:** converts the pressure from this cell into a force on the satellite, scales it, and adds it to the total force `F`.

**Why:** `force()` evaluates every macro-model surface: whether it faces the cell, and how much it absorbs, reflects and diffuses. It does this separately for the visible band (reflected sunlight) and the infrared band (Earth emission), because surface properties differ between the two. It also accumulates the absorbed radiation in `absorbedPressure` for TRP. `factorEarth` scales only the returned force, not the absorbed part.

> Unchanged. The shortwave flux enters through `eReflectivity` and is treated as visible light, like the albedo-based value. Changing the ERP input therefore also changes TRP slightly.

---

## Summary

The loop finds every grid cell that can see the satellite and computes how much reflected sunlight and thermal emission reaches the satellite from that cell. It then turns that into a force via the macro model and sums over all cells.

Before the change, the physics of the reflected part was in the geometry (`f`, `cosIncident`) and the data entered only through `dataAlbedo(i)` and `dataFlux(i)`. With the change, reflected shortwave can alternatively enter as a flux `dataSwFlux(i)`, so for hourly reanalysis data both reflected and emitted radiation come directly from the data, and the model contributes only the transfer geometry `f`.