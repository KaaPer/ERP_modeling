# highpass_response.py

Plots the frequency response of the high-pass filter used in `compare_erp.py`, as a thesis figure. Needs no data.

## Requirements

- Python 3.9+, `numpy`, `scipy`, `matplotlib`

## Usage

```bash
python -m figures.highpass_response
```

There are no options; the filter is set by the constants below.

## Filter

Butterworth high-pass as in `compare_erp.py`, as second-order sections (`scipy.signal.butter`, `output="sos"`). `compare_erp.py` applies it forward and backward (`sosfiltfilt`, zero phase), so the effective amplitude response is |H(f)|², the square of the single-pass response. The script plots this effective gain.

| Constant | Value | Meaning |
|---|---|---|
| `ORDER` | 4 | Butterworth order (single pass) |
| `CUTOFF_HOURS` | 6.0 | cut-off period [h], i.e. 4 cycles per day |
| `SAMPLING_S` | 10.0 | sampling interval [s] of the synchronized series |
| `REVS_PER_DAY` | 15.37 | mean orbital frequency of GRACE-FO, only for the marks and the upper axis |

`ORDER`, `CUTOFF_HOURS` and `SAMPLING_S` must match `HIGHPASS_ORDER`, `highpass_hours` and the sampling in `compare_erp.py`; they are not imported from there.

## Output

`PLOT_DIR` (`output_dir` in `config.json`):

| File | Content |
|---|---|
| `highpass_response.pdf`, `.png` | effective gain over frequency (cycles per day, log scale, 0.1 to 1000), upper axis in cycles per revolution; marks at 1/day, the cut-off and 1/rev to 5/rev |

Serif font and Computer Modern math, figure width 6.3 in, to match the LaTeX document.

Console:

```
gain at 1/day <g>, at cut-off <g>, at 1/rev <g>
saved .../highpass_response.pdf/.png
```

The effective gain at the cut-off is 0.5 (−6 dB), since the single-pass gain of a Butterworth filter at its cut-off is 1/√2.
