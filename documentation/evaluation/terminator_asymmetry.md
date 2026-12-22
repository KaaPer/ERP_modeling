# terminator_asymmetry.py

Compares the two terminator crossings of the sub-satellite point in the Sun-relative maps of `argument_of_latitude.py`. Along the orbit, u − u_sun increases, so the sub-satellite point crosses from day to night at u − u_sun = 90° and from night to day at 270°. A cause that is symmetric about the Sun–orbit plane (correctly time-tagged hourly input, Lambertian reflection) gives the same values at mirror-image positions of the two crossings. A time-tag offset of an input shifts the terminator in one direction and breaks this symmetry. Used to check whether the deterioration of the hourly inputs at high |β|, which is localized at the terminator crossings, is caused by a time-tag offset.

The test detects only an offset. Hourly smearing of a correctly time-tagged input and the Lambertian reflection are both symmetric and cannot be separated with it.

## Requirements

- Python 3.9+
- `numpy`
- `compare_erp.py` in the package `evaluation` (for `OUT_DIR`) with its requirements

## Input

The Sun-relative maps written by `argument_of_latitude.py` with `--sun-relative` in `<output_dir>/all/argument_of_latitude/`:

| File | Content |
|---|---|
| `acc_z_du.npz` | relative change of the high-pass (< 6 h) radial residual RMS per day and u − u_sun bin with respect to the CERES climatology [%] |
| `erp_z_du.npz` | mean radial ERP-only difference per day and u − u_sun bin [nm/s²] |

Each file contains the days, the bin width, the daily β and one map per model pair (`<a>_minus_<b>`). A missing file is reported and skipped.

## Usage

```bash
python -m evaluation.argument_of_latitude --sun-relative
python -m evaluation.argument_of_latitude --comparison erp --sun-relative
python -m evaluation.terminator_asymmetry
```

No arguments.

## Processing

1. **Classes**: the days are split by the daily β into |β| < 60° and |β| ≥ 60°.
2. **Offsets**: bins are addressed by their offset x from the crossing, from −`RANGE` to `RANGE` in steps of the bin width; x ≥ 0 lies on the night side. For the day → night crossing, x is counted with u − u_sun from 90°, for the night → day crossing against u − u_sun from 270°. The same x therefore denotes mirror-image bins, e.g. x = 0 is the bin 90–95° at the day → night crossing and 265–270° at the night → day crossing.
3. **Profiles**: per class, model pair and crossing, the mean over all days of each bin (NaN bins ignored).
4. **Difference**: day → night minus night → day for each x.

## Output

Console only, one table per file, class and model pair:

```
=== acc_z_du.npz  (… days, bin 5 deg)
x [deg] = bin [x, x + bin) from the crossing, positive toward the night side

--- |beta| >= 60: … days

ACC_minus_CERES-1h
     x   day->night  night->day     diff
 -30.0       …           …           …
   …
  25.0       …           …           …
```

Interpretation:

| Map | Symmetric (diff ≈ 0 within the day-to-day scatter) | Asymmetric |
|---|---|---|
| `erp_z_du`, ERA5-1h − CERES-1h | no time offset between the two hourly inputs | time offset between ERA5 and CERES (opposite signs at the two crossings) |
| `erp_z_du`, hourly − CERES-clim | input consistent with the Sun position of the climatology model | time offset of the hourly input |
| `acc_z_du`, ACC − hourly | deterioration at high \|β\| not caused by a time offset | time offset contributes to the deterioration |

## Configuration

Constants in the script:

| Constant | Meaning |
|---|---|
| `DIR` | directory of the input files (`OUT_DIR/all/argument_of_latitude`) |
| `CLASSES` | β classes as name → selection function of the daily β |
| `RANGE` | evaluated offsets from the crossing [deg] |
