"""Frequency response of the high-pass filter used in compare_erp.py (thesis figure, section 4.4).

Zero-phase Butterworth (order 4, applied forward and backward), cut-off period 6 h, sampling 10 s.
The effective response of the forward-backward filter is |H(f)|^2.

Usage:  python -m figures.highpass_response      -> <output_dir>/highpass_response.pdf / .png
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter, sosfreqz

from common import config

ORDER = 4
CUTOFF_HOURS = 6.0
SAMPLING_S = 10.0
REVS_PER_DAY = 15.37          # GRACE-FO, mean orbital frequency estimated from the data
PLOT_DIR = config.OUTPUT_DIR           # from config.json
OUT = PLOT_DIR / "highpass_response"

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 10,
                     "axes.linewidth": 0.8, "lines.linewidth": 1.2})

fs_cpd = 86400 / SAMPLING_S                       # sampling frequency [cycles per day]
sos = butter(ORDER, 24 / CUTOFF_HOURS, btype="highpass", fs=fs_cpd, output="sos")
f = np.logspace(-1, np.log10(fs_cpd / 2), 4000)   # cycles per day
_, h = sosfreqz(sos, worN=f, fs=fs_cpd)
gain = np.abs(h) ** 2                              # forward + backward

fig, ax = plt.subplots(figsize=(6.3, 3.0))
ax.semilogx(f, gain, color="black")
ax.axvline(24 / CUTOFF_HOURS, color="black", ls="--", lw=0.8)
ax.text(24 / CUTOFF_HOURS * 1.06, 0.08, "cut-off\n6 h", va="bottom", fontsize=9)
for n in range(1, 6):
    ax.axvline(n * REVS_PER_DAY, color="0.6", ls=":", lw=0.8)
ax.text(REVS_PER_DAY * 1.04, 0.55, "1/rev", fontsize=9, color="0.35")
ax.text(5 * REVS_PER_DAY * 1.04, 0.55, "5/rev", fontsize=9, color="0.35")
ax.axvline(1, color="0.6", ls=":", lw=0.8)
ax.text(1.04, 0.55, "1/day", fontsize=9, color="0.35")
ax.set_xlim(0.1, 1000)
ax.set_ylim(-0.02, 1.05)
ax.set_xlabel("frequency [cycles per day]")
ax.set_ylabel(r"gain $|H(f)|^2$")
sec = ax.secondary_xaxis("top", functions=(lambda x: x / REVS_PER_DAY, lambda x: x * REVS_PER_DAY))
sec.set_xlabel("frequency [cycles per revolution]")
ax.grid(alpha=0.3, which="both", lw=0.4)
fig.tight_layout()
OUT.parent.mkdir(parents=True, exist_ok=True)
for ext in ("pdf", "png"):
    fig.savefig(OUT.with_suffix("." + ext), dpi=200)
gain_at = lambda x: float(np.abs(sosfreqz(sos, worN=[x], fs=fs_cpd)[1][0]) ** 2)
print(f"gain at 1/day {gain_at(1):.4f}, at cut-off {gain_at(24/CUTOFF_HOURS):.3f}, at 1/rev {gain_at(REVS_PER_DAY):.5f}")
print(f"saved {OUT}.pdf/.png")
