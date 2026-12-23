# check_sampling.py

Prints the number of epochs, the median sampling interval and the most frequent intervals of GROOPS instrument files, to check the sampling and find gaps before the simulations.

## Requirements

- Python 3.9+, `numpy`

## Input

One or more GROOPS instrument files in **text** format (orbit, attitude, accelerometer). Convert binary `.dat` files first with GROOPS `FileConvert`.

## Usage

```bash
python -m checks.check_sampling <data_dir>/Orbit/GRACEFO-1_reducedDynamicOrbit_2026-01-15.txt
python -m checks.check_sampling <data_dir>/Attitude/GRACEFO-1_attitude_2026-01-*.txt
```

There are no options; every argument is a file (`--help` shows the usage).

## Processing

- Lines starting with `#` are skipped.
- Data lines are the lines with the most frequent number of columns; header, type and count lines have a different number of columns and are ignored.
- The first column is the epoch in MJD. The intervals between consecutive epochs are converted to seconds and rounded to 1 ms.

## Output

One line per file:

```
<file>: <epochs> epochs, median <dt> s, intervals {<dt>: <count>, ...}
```

The interval dictionary holds the five most frequent intervals. A regular file shows a single interval; gaps appear as additional, longer intervals with small counts.

## Notes

- The whole file is read into memory.
- Gaps are only reported as intervals, not with their epochs. For the position of gaps in accelerometer data, use `check_accelerometer.py`.
