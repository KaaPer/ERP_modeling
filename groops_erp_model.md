# GROOPS Earth Radiation Pressure (ERP)

Source: `source/classes/miscAccelerations/miscAccelerationsRadiationPressure.h`, function `MiscAccelerationsRadiationPressure::acceleration()`

## Full code block

```cpp
// Earth Radiation Pressure (ERP)
// ------------------------------
if((factorEarth || factorThermal) && (hasAlbedo || hasFlux))
{
  Vector dataAlbedo, dataFlux;
  if(hasAlbedo) dataAlbedo = fileAlbedoTimeSeries.data(time);
  if(hasFlux)   dataFlux   = fileFluxTimeSeries.data(time);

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
    if(hasAlbedo)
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
}
```

## Context

Frames used:

- **TRF**: Earth-fixed frame. The grid `points` are stored here.
- **CRF**: inertial frame. The satellite `position` and the Sun position from the ephemerides are given here.
- **SRF**: satellite body frame. The macro-model surface normals are defined here, so all directions are transformed into SRF.

Before this block, the following are already computed in SRF: `posSat` (satellite position) and `posSun` (Sun position), both measured from Earth's centre. `F` already contains the SRP force.

---

## Line by line

### Entry condition

```cpp
if((factorEarth || factorThermal) && (hasAlbedo || hasFlux))
```

**What:** runs the ERP block only if ERP or TRP is active *and* at least one input file is loaded.

**Why:** with both factors 0 or no data, there's nothing to compute, so it saves the expensive loop. `factorThermal` is included because TRP needs the Earth radiation the satellite absorbs, even if the ERP force itself is switched off.

---

### Data containers

```cpp
Vector dataAlbedo, dataFlux;
```

**What:** declares two empty vectors for this epoch's grid values.

**Why:** they're declared outside the `if`s so they're available in the loop below. They stay empty if the corresponding file isn't used.

---

### Reading the data for this epoch

```cpp
if(hasAlbedo) dataAlbedo = fileAlbedoTimeSeries.data(time);
if(hasFlux)   dataFlux   = fileFluxTimeSeries.data(time);
```

**What:** gets the albedo and longwave values of all grid cells at the current epoch, interpolated in time by the file class.

**Why:** the data is read once per epoch, not once per cell. Entry `i` belongs to grid cell `i`. This is where the input data (CERES, ERA5, …) enters the model.

---

### Loop over grid cells

```cpp
for(UInt i=0; i<points.size(); i++)
```

**What:** loops over all grid cells.

**Why:** the Earth is discretised into cells, and the total ERP force is the sum of the contributions of all cells.

---

### Cell position in the satellite frame

```cpp
Vector3d posEarth = rotSat.inverseRotate(rotEarth.inverseRotate(points.at(i)));
```

**What:** transforms the cell position from the Earth-fixed frame (TRF) into the inertial frame (CRF), then into the satellite body frame (SRF).

**Why:** the grid is fixed to the rotating Earth, so its inertial position changes every epoch. The satellite surfaces are defined in SRF, so all directions must end up there to be compared with surface normals.

---

### Direction from cell to satellite

```cpp
Vector3d directionEarthSat = posSat-posEarth;
```

**What:** the vector from the cell to the satellite.

**Why:** this is the direction the radiation travels from this cell. `force()` needs it to determine which surfaces are hit and at what angle.

---

### Distance and unit direction

```cpp
const Double distanceEarthSat = directionEarthSat.normalize();
```

**What:** scales the vector to unit length and returns its original length.

**Why:** directions are needed as unit vectors for the angle computations. The distance is needed for the inverse-square falloff.

---

### Emission angle

```cpp
const Double cosReflexion = inner(directionEarthSat, normalize(posEarth));
```

**What:** the cosine of the angle between the cell's local vertical and the direction to the satellite, i.e. the satellite's zenith angle as seen from the cell.

**Why:** this is the emission angle. A Lambertian surface appears dimmer at low angles because its projected area is smaller. The local vertical is approximated by the radial direction `normalize(posEarth)`, a spherical approximation.

---

### Visibility check

```cpp
if(cosReflexion <= 0)
  continue;
```

**What:** skips the cell if the satellite is at or below its horizon.

**Why:** such a cell can't send radiation to the satellite. `continue` jumps directly to the next iteration. For a LEO satellite this excludes the large majority of cells.

---

### Geometric transfer factor

```cpp
const Double f = cosReflexion*areas.at(i)/(PI*distanceEarthSat*distanceEarthSat);
```

**What:** the geometric transfer factor from the cell to the satellite.

**Why:** for a Lambertian surface with exitance $M$ [W/m²], the irradiance at distance $d$ is

$$E = \frac{M \, A \cos\theta}{\pi \, d^2}$$

`f` is everything except $M$, so it can be reused for both reflected and emitted radiation. The $1/\pi$ comes from the Lambertian assumption: the radiation is spread evenly over the hemisphere.

---

### Reflected shortwave – initialisation

```cpp
Double eReflectivity = 0;
```

**What:** initialises the reflected shortwave pressure from this cell to 0.

**Why:** it stays 0 if there's no albedo file or the cell is in darkness.

---

### Reflected shortwave – only with albedo data

```cpp
if(hasAlbedo)
{
```

**What:** computes reflected sunlight only if albedo data is loaded.

**Why:** without that file, `dataAlbedo` is empty and must not be accessed.

---

### Direction from Sun to cell

```cpp
Vector3d directionSunEarth = posEarth-posSun;
```

**What:** the vector from the Sun to the cell.

**Why:** needed to determine how steeply sunlight hits the cell and how far the cell is from the Sun.

---

### Sun distance and unit direction

```cpp
const Double distanceSunEarth = directionSunEarth.normalize();
```

**What:** the unit direction plus the Sun-cell distance.

**Why:** the direction is for the angle, the distance for scaling the solar constant.

---

### Solar zenith angle

```cpp
const Double cosIncident = -inner(directionSunEarth, normalize(posEarth));
```

**What:** the cosine of the solar zenith angle at the cell.

**Why:** sunlight arriving at an angle spreads over a larger area, so the irradiance on the ground scales with $\cos\theta$. The minus sign is needed because `directionSunEarth` points *away* from the Sun, while the angle is measured toward the Sun.

---

### Day/night check

```cpp
if(cosIncident > 0)
```

**What:** continues only if the Sun is above the cell's horizon.

**Why:** a cell at night reflects no sunlight. This is also why albedo values at night don't matter.

---

### Reflected radiation pressure

```cpp
eReflectivity = f * dataAlbedo(i) * cosIncident * solarflux/LIGHT_VELOCITY * std::pow(AU/distanceSunEarth, 2);
```

**What:** the radiation pressure at the satellite from sunlight reflected by this cell.

**Why:** it's built in four steps:

- `solarflux · (AU/r)²` is the solar flux at the cell's actual Sun distance,
- `× cosIncident` is the flux on the horizontal ground,
- `× dataAlbedo(i)` is the reflected fraction, i.e. the cell's exitance $M$,
- `× f / c` is the irradiance at the satellite, converted to pressure [N/m²].

---

### Emitted longwave – initialisation

```cpp
Double eEmittance = 0;
```

**What:** initialises the emitted longwave pressure from this cell.

**Why:** it stays 0 if there's no longwave file.

---

### Emitted radiation pressure

```cpp
if(hasFlux)
  eEmittance = f * dataFlux(i)/LIGHT_VELOCITY;
```

**What:** the radiation pressure at the satellite from this cell's thermal emission.

**Why:** the longwave flux from the file already *is* the exitance $M$, so only the transfer factor `f` and the division by $c$ are needed. There's no Sun dependency, because Earth emits day and night.

---

### Force from this cell

```cpp
F += factorEarth * force(satellite, directionEarthSat, eReflectivity, eEmittance, absorbedPressure);
```

**What:** converts the pressure from this cell into a force on the satellite, scales it, and adds it to the total force `F`.

**Why:** `force()` evaluates every macro-model surface: whether it faces the cell, and how much it absorbs, reflects and diffuses. It does this separately for the visible band (reflected sunlight) and the infrared band (Earth emission), because surface properties differ between the two. It also accumulates the absorbed radiation in `absorbedPressure` for TRP. `factorEarth` scales only the returned force, not the absorbed part.

---

## Summary

The loop finds every grid cell that can see the satellite and computes how much reflected sunlight and thermal emission reaches the satellite from that cell. It then turns that into a force via the macro model and sums over all cells.

The physics is in the geometry (`f`, `cosIncident`). The data enters only through `dataAlbedo(i)` and `dataFlux(i)`.