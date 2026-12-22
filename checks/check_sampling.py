import sys
from collections import Counter
import numpy as np

for f in sys.argv[1:]:
    rows = [l.split() for l in open(f) if not l.startswith("#")]
    n = Counter(len(r) for r in rows).most_common(1)[0][0]   # data rows only
    t = np.array([float(r[0]) for r in rows if len(r) == n])
    dt = np.round(np.diff(t) * 86400, 3)                      # [s]
    print(f"{f}: {len(t)} epochs, median {np.median(dt)} s, "
          f"intervals {dict(Counter(dt).most_common(5))}")