# check_climatology.py

Checks whether a GROOPS GriddedDataTimeSeries is a repeating monthly climatology, i.e. whether the same 12 calendar-month fields are stored for every year. Used to verify the CERES SYN1deg albedo and longwave climatology shipped with GROOPS (`{groopsDataDir}/earthRadiationPressure/`), which is the default input of the radiation pressure model.

## Requirements

- Python 3.9+
- `tqdm`

## Input

GROOPS GriddedDataTimeSeries in **text** format, e.g. the GROOPS climatology files

| File | Content |
|---|---|
| `CERES_SYN1deg_albedo_climatology.dat` | monthly albedo (unitless) |
| `CERES_SYN1deg_longwaveFlux_climatology.dat` | monthly emitted longwave flux [W/m²] |

The files in `groopsDataDir` are binary; convert them to text with GROOPS `FileConvert` (`.dat` → `.txt`) first.

## Usage

```bash
python -m checks.check_climatology CERES_SYN1deg_albedo_climatology.txt
python -m checks.check_climatology CERES_SYN1deg_albedo_climatology.txt CERES_SYN1deg_longwaveFlux_climatology.txt
```

Several files are checked one after another. Exit code 0 if all files are repeating monthly climatologies, 1 otherwise.

## Processing

1. **Header**: spline degree and number of epochs from the second header line.
2. **Epochs**: all values of the `# times` block (several per line possible), converted from MJD to UTC.
3. **Fields**: the file is streamed; the text of every data block (the lines after `# data…`) is hashed (MD5). Identical hashes mean bit-identical text, i.e. identical fields. Field count must be epochs − 1 for spline degree 0 (one constant value per interval), epochs otherwise.
4. **Monthly nodes**: all epochs on the 1st of a month, 00:00 UTC, in consecutive months. Otherwise the per-month check is skipped.
5. **Per calendar month**: fields are grouped by the month of their start epoch. For every month with more than one distinct field, the years that differ from the most common field are listed (at most 10).

## Output

Console only, e.g. for the GROOPS albedo climatology:

```
file: CERES_SYN1deg_albedo_climatology.txt
spline degree 0, 2413 epochs, 2412 fields
covers 1900-01-01_00-00-00 ... 2101-01-01_00-00-00
epochs monthly (1st of month, 00:00 UTC): yes
distinct fields: 12
distinct fields per calendar month: Jan 1, Feb 1, Mar 1, Apr 1, May 1, Jun 1, Jul 1, Aug 1, Sep 1, Oct 1, Nov 1, Dec 1
-> repeating monthly climatology: the same 12 fields in every year
```

The repetition is therefore contained in the file (monthly nodes 1900–2100); the model reads the field of the current month directly and needs no wrapping of the date. With spline degree 0 the field changes stepwise on the 1st of each month at 00:00 UTC.

## Configuration

All input from the command line. Constants in the script:

| Constant | Meaning |
|---|---|
| `PROGRESS_STEP` | progress bar update interval |
| `MAX_LISTED` | maximum number of deviating years listed per calendar month |
