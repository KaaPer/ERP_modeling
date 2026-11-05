# download_itsg.py

Downloads GRACE-FO 1 attitude and reduced-dynamic orbits from the ITSG server (TU Graz) and unpacks them into the folders used by the GROOPS loop.

## Requirements

- Python 3.9+
- `tqdm` (everything else is standard library)

## Usage

```bash
python download_itsg.py                                   # period configured in the script (START, END)
python download_itsg.py --start 2026-03-01 --end 2026-03-31
```

| Argument | Effect |
|---|---|
| `--start YYYY-MM-DD` | first day (default `START`) |
| `--end YYYY-MM-DD` | last day (default `END`) |

Several periods in one go:

```bash
for p in "2025-09-01 2025-10-31" "2026-03-01 2026-03-31"; do
    set -- $p; python download_itsg.py --start $1 --end $2
done
```

## Source

```
https://ftp.tugraz.at/pub/ITSG/satelliteOrbitProducts/operational/GRACEFO-1/<product>/<year>/GRACEFO-1_<product>_<date>.txt.gz
```

| Product | Content | Local folder |
|---|---|---|
| `attitude` | rotation SRF → CRF as quaternions, 10 s | `~/Masterarbeit-Data/Attitude` |
| `reducedDynamicOrbit` | position and velocity in the CRF, 10 s | `~/Masterarbeit-Data/Orbit` |

Both are GROOPS instrument files in text format and are used directly by `SimulateAccelerometer` (`inputfileStarCamera`, `inputfileOrbit`). Both midnight epochs are included in each daily file.

## Behaviour

- Files already present (unpacked) are skipped, so the script can be rerun after an interruption.
- Each download is retried 3 times on network errors.
- The summary at the end lists days **not on the server** (data gaps of the ITSG products, e.g. 2026-03-21) and **failed** downloads (rerun to retry).

## Configuration

| Constant | Default | Meaning |
|---|---|---|
| `BASE_URL` | ITSG operational products | server path |
| `SATELLITE` | `GRACEFO-1` | satellite |
| `DATA_DIR` | `~/Masterarbeit-Data` | local root |
| `PRODUCTS` | attitude, reducedDynamicOrbit | product → (local folder, extensions to try) |
| `RETRIES` | 3 | download attempts per file |

## Check after downloading

```bash
cd ~/Masterarbeit-Data
for m in 2026-03 2026-06; do echo "$m  orbit $(ls Orbit | grep -c _$m-)  attitude $(ls Attitude | grep -c _$m-)"; done
```
