# check_accelerometer.py

Checks a GROOPS accelerometer file for missing days, incomplete days and gaps, before running the simulations.

## Requirements

- Python 3.9+, `numpy`

## Input

A GROOPS ACCELEROMETER instrument file in **text** format. Convert the binary monthly file first with GROOPS `FileConvert` (`gracefo1_accelerometer_2026-03.dat` → `.txt`).

## Usage

```bash
python -m checks.check_accelerometer gracefo1_accelerometer_2026-03.txt --start 2026-03-01 --end 2026-03-31
python -m checks.check_accelerometer <file> --min-coverage 0.9 --gap 30
```

| Argument | Default | Effect |
|---|---|---|
| `file` | | accelerometer text file |
| `--start`, `--end` | first / last day in the file | period to check |
| `--min-coverage` | 0.95 | days below this fraction of the expected epochs count as incomplete |
| `--gap` | 60 | report gaps longer than this [s] |

## Output

```
file      gracefo1_accelerometer_2026-03.txt
epochs    518400, 2026-03-01 00:00:00 ... 2026-03-31 23:59:55
sampling  5.000 s -> 17280 epochs per full day

day           MJD  epochs  coverage
2026-03-01  61100   17280   100.0%
...
2026-03-04  61103       0     0.0%  MISSING

gaps longer than 60 s: 1
  2026-03-03 23:59:55 ... 2026-03-05 00:00:00  (24.00 h)

summary: 31 days, 1 missing, 0 incomplete (< 95%)
for evaluation/compare_erp.py (COMPARISONS):  "exclude_days": ["2026-03-04"]
```

- The sampling is taken from the median epoch spacing.
- Gaps at the start or end of the period ("start of period", "end of period") are listed and counted like the other gaps.
- The last line is a ready-made list for `exclude_days` in `COMPARISONS` of `evaluation/compare_erp.py`. Missing days are skipped there automatically anyway; the list is mainly useful for incomplete days.

## Notes

Missing accelerometer days cannot be fixed. The check tells you in advance which days will be absent from the accelerometer comparison. Days with data that is present but faulty (outliers) only show up in `compare_erp.py` and are handled there by the automatic exclusion rule.
