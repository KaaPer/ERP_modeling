"""Download and unpack GRACE-FO attitude and reduced-dynamic orbits from the ITSG FTP server (via HTTPS).

Files already present (unpacked) are skipped, so the script can be rerun after an interruption.

Usage:
    python download_itsg.py                                  # period configured below
    python download_itsg.py --start 2026-05-01 --end 2026-05-31
"""
import argparse
import gzip
import shutil
import time
import urllib.error
import urllib.request
from datetime import date, timedelta
from pathlib import Path

from tqdm import tqdm

BASE_URL = "https://ftp.tugraz.at/pub/ITSG/satelliteOrbitProducts/operational"
SATELLITE = "GRACEFO-1"
DATA_DIR = Path.home() / "Masterarbeit-Data"

START = date(2026, 5, 1)
END = date(2026, 5, 31)

# product -> (local directory, file extensions to try in this order)
PRODUCTS = {
    "attitude":            (DATA_DIR / "Attitude", [".txt"]),
    "reducedDynamicOrbit": (DATA_DIR / "Orbit",    [".txt"]),
}

RETRIES = 3


def download(url, target):
    """Download url (.gz) and unpack it to target. Returns False if the file does not exist (404)."""
    tmp = target.with_suffix(target.suffix + ".gz.part")
    for attempt in range(1, RETRIES + 1):
        try:
            with urllib.request.urlopen(url, timeout=60) as response, open(tmp, "wb") as f:
                shutil.copyfileobj(response, f)
            with gzip.open(tmp, "rb") as src, open(target, "wb") as dst:
                shutil.copyfileobj(src, dst)
            tmp.unlink()
            return True
        except urllib.error.HTTPError as e:
            tmp.unlink(missing_ok=True)
            if e.code == 404:
                return False
            err = e
        except (urllib.error.URLError, OSError, EOFError) as e:
            tmp.unlink(missing_ok=True)
            target.unlink(missing_ok=True)
            err = e
        time.sleep(2 * attempt)
    raise RuntimeError(f"{url}: {err}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--start", type=date.fromisoformat, default=START)
    parser.add_argument("--end", type=date.fromisoformat, default=END)
    args = parser.parse_args()

    days = [args.start + timedelta(days=i) for i in range((args.end - args.start).days + 1)]
    missing, failed, formats = [], [], {}

    for product, (out_dir, extensions) in PRODUCTS.items():
        out_dir.mkdir(parents=True, exist_ok=True)
        for day in tqdm(days, desc=product, unit="day"):
            name = f"{SATELLITE}_{product}_{day.isoformat()}"
            if any((out_dir / f"{name}{ext}").exists() for ext in extensions):
                continue
            for ext in extensions:
                url = f"{BASE_URL}/{SATELLITE}/{product}/{day.year}/{name}{ext}.gz"
                try:
                    if download(url, out_dir / f"{name}{ext}"):
                        formats.setdefault(product, set()).add(ext)
                        break
                except RuntimeError as e:
                    failed.append(str(e))
                    break
            else:
                missing.append(f"{product} {day.isoformat()}")

    print(f"\nperiod {args.start} ... {args.end} ({len(days)} days)")
    for product, exts in formats.items():
        print(f"  {product}: downloaded as {', '.join(sorted(exts))}")
    if missing:
        print(f"not on server ({len(missing)}):")
        for m in missing:
            print(f"  {m}")
    if failed:
        print(f"failed ({len(failed)}), rerun to retry:")
        for f in failed:
            print(f"  {f}")
    if not missing and not failed:
        print("all files complete")


if __name__ == "__main__":
    main()
