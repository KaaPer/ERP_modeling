"""Runs the whole processing chain, from the downloads to the evaluation, for a range of months.

Per month:
    era5     python -m download.download_era5 <YYYY-MM>
    itsg     python -m download.download_itsg --start <first day> --end <last day>
    ceres    python -m groops.ceres_to_groops <CERES file>
    groops   GROOPS with groops/erp_model_month_template.xml, filled in for the month
then once:
    evaluation  python run_all.py

Manual prerequisites (checked before anything is started):
    <data_dir>/CERES/CERES_SYN1deg-1H_*_Subset_<YYYYMMDD>-<YYYYMMDD>.nc   CERES subset of the month
    <data_dir>/Grace_Acc/gracefo1_accelerometer_<YYYY-MM>.dat             calibrated accelerometer
    ~/.cdsapirc                                                           CDS token (ERA5 download)
    "groops", "groops_data_dir" in config.json                            GROOPS command and data directory

Usage:
    python run_pipeline.py --start 2025-09 --end 2026-08
    python run_pipeline.py --start 2026-03 --list
    python run_pipeline.py --start 2026-03 --from groops_2026-03
    python run_pipeline.py --start 2026-03 --only ceres_2026-03 --force

Steps whose results exist are skipped (the downloads check this themselves; ceres: both text files exist;
groops: flux files and all simulation files of every day exist); --force runs them anyway. The generated
GROOPS scripts are kept in <data_dir>/groops_scripts/ as a record of the processing.
"""
import argparse
import shlex
import shutil
import subprocess
import sys
import time
from datetime import date, timedelta
from pathlib import Path
from string import Template

from common import config

REPO = Path(__file__).resolve().parent
TEMPLATE = REPO / "groops" / "erp_model_month_template.xml"
SCRIPT_DIR = config.DATA_DIR / "groops_scripts"
SIMULATIONS = [f"simulate-accelerometer_{m}{s}.txt" for m in ("ERA5", "CERES-albedo", "CERES-syn1deg")
               for s in ("", "_erp_only")]
MJD0 = date(1858, 11, 17)


def month_range(start, end):
    months, d = [], date.fromisoformat(start + "-01")
    while d <= date.fromisoformat(end + "-01"):
        months.append(f"{d:%Y-%m}")
        d = (d + timedelta(days=32)).replace(day=1)
    return months


def month_info(month):
    """Dates and file names of one month."""
    first = date.fromisoformat(month + "-01")
    nxt = (first + timedelta(days=32)).replace(day=1)
    last = nxt - timedelta(days=1)
    era5 = f"reanalysis-era5-single-levels_tisr-tsr-ttr_{first:%Y%m%d}h01-{nxt:%Y%m%d}h00"
    ceres = f"{first:%Y%m%d}h00-{nxt:%Y%m%d}h00"
    return {
        "first": first, "last": last, "next": nxt,
        "era5_flux": [config.DATA_DIR / f"{era5}_{k}.dat" for k in ("sw", "lw")],
        "ceres_txt": [config.DATA_DIR / f"ceres-syn1deg-1h_{k}_{ceres}.txt" for k in ("sw", "lw")],
        "ceres_dat": [config.DATA_DIR / f"ceres-syn1deg-1h_{k}_{ceres}.dat" for k in ("sw", "lw")],
        "acc": config.ACC_DIR / f"gracefo1_accelerometer_{month}.dat",
        "days": [first + timedelta(days=i) for i in range((nxt - first).days)],
        "template": {"month": month, "mjd_start": (first - MJD0).days, "mjd_end": (nxt - MJD0).days,
                     "era5_first": f"{first:%Y%m%d}h01", "first_h00": f"{first:%Y%m%d}h00",
                     "next_h00": f"{nxt:%Y%m%d}h00"},
    }


def ceres_input(info):
    """The CERES subset of the month in <data_dir>/CERES/, or None."""
    files = sorted(config.CERES_DIR.glob(f"CERES_SYN1deg-1H_*_Subset_{info['first']:%Y%m%d}-{info['last']:%Y%m%d}.nc"))
    return files[0] if len(files) == 1 else None


def groops_done(info):
    files = info["era5_flux"] + info["ceres_dat"]
    files += [config.DATA_DIR / f"{d}" / s for d in info["days"] for s in SIMULATIONS]
    return all(f.exists() for f in files)


def write_groops_script(month, info):
    values = {**info["template"], "data_dir": config.DATA_DIR.as_posix(),
              "groops_data_dir": config.GROOPS_DATA_DIR.as_posix()}
    SCRIPT_DIR.mkdir(parents=True, exist_ok=True)
    path = SCRIPT_DIR / f"erp_model_{month}.xml"
    path.write_text(Template(TEMPLATE.read_text()).substitute(values))
    return path


def steps(months):
    """(name, month, kind) in processing order."""
    out = [(f"{kind}_{m}", m, kind) for m in months for kind in ("era5", "itsg", "ceres", "groops")]
    return out + [("evaluation", None, "evaluation")]


def command(month, kind, info):
    """Command of a step, or None for the GROOPS step (needs the generated script first)."""
    py = [sys.executable, "-m"]
    if kind == "era5":
        return py + ["download.download_era5", month]
    if kind == "itsg":
        return py + ["download.download_itsg", "--start", f"{info['first']}", "--end", f"{info['last']}"]
    if kind == "ceres":
        return py + ["groops.ceres_to_groops", str(ceres_input(info))]
    if kind == "evaluation":
        return [sys.executable, "run_all.py"]
    return None


def skip(kind, info, force):
    if force or kind in ("era5", "itsg", "evaluation"):   # the downloads skip existing files themselves
        return False
    if kind == "ceres":
        return all(f.exists() for f in info["ceres_txt"])
    return groops_done(info)


def check_prerequisites(todo, infos, force):
    missing = []
    kinds = {kind for _, _, kind in todo}
    if "era5" in kinds and not (Path.home() / ".cdsapirc").exists():
        missing.append(f"{Path.home() / '.cdsapirc'} (CDS token, see documentation/download/download_era5.md)")
    if "groops" in kinds:
        if not config.GROOPS:
            missing.append('"groops" in config.json (GROOPS command)')
        elif not shutil.which(shlex.split(config.GROOPS)[0]):
            missing.append(f"GROOPS command not found: {shlex.split(config.GROOPS)[0]}")
        if not config.GROOPS_DATA_DIR or not config.GROOPS_DATA_DIR.is_dir():
            missing.append(f'"groops_data_dir" in config.json (GROOPS data directory): {config.GROOPS_DATA_DIR}')
    for _, month, kind in todo:
        info = infos.get(month)
        if kind == "ceres" and not skip(kind, info, force) and ceres_input(info) is None:
            missing.append(f"{config.CERES_DIR}/CERES_SYN1deg-1H_*_Subset_"
                           f"{info['first']:%Y%m%d}-{info['last']:%Y%m%d}.nc (exactly one file)")
        if kind == "groops" and not skip(kind, info, force) and not info["acc"].exists():
            missing.append(str(info["acc"]))
    return missing


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--start", required=True, metavar="YYYY-MM", help="first month")
    parser.add_argument("--end", metavar="YYYY-MM", help="last month (default: --start)")
    parser.add_argument("--from", dest="from_step", metavar="STEP", help="start at this step")
    parser.add_argument("--only", metavar="STEP", help="run only this step")
    parser.add_argument("--list", action="store_true", help="list the steps and exit")
    parser.add_argument("--force", action="store_true", help="run steps even if their results exist")
    parser.add_argument("--no-evaluation", action="store_true", help="skip run_all.py at the end")
    args = parser.parse_args()

    months = month_range(args.start, args.end or args.start)
    if not months:
        raise SystemExit("--end is before --start")
    infos = {m: month_info(m) for m in months}
    todo = [s for s in steps(months) if not (args.no_evaluation and s[2] == "evaluation")]
    names = [name for name, _, _ in todo]
    for value in (args.from_step, args.only):
        if value and value not in names:
            raise SystemExit(f"unknown step {value!r}, see --list")
    if args.only:
        todo = [s for s in todo if s[0] == args.only]
    elif args.from_step:
        todo = todo[names.index(args.from_step):]

    if args.list:
        for name, month, kind in todo:
            info = infos.get(month)
            state = "  (done, skipped)" if info and skip(kind, info, args.force) else ""
            cmd = command(month, kind, info) if kind != "ceres" or ceres_input(info) else None
            text = (f"{config.GROOPS} {SCRIPT_DIR / f'erp_model_{month}.xml'}" if kind == "groops"
                    else "python " + " ".join(cmd[1:]) if cmd else "python -m groops.ceres_to_groops (CERES file missing)")
            print(f"{name:<20} {text}{state}")
        return

    missing = check_prerequisites(todo, infos, args.force)
    if missing:
        raise SystemExit("missing prerequisites:\n  " + "\n  ".join(missing))

    print(f"data   {config.DATA_DIR}\noutput {config.OUTPUT_DIR}\nmonths {', '.join(months)}\n")
    durations = []
    for name, month, kind in todo:
        info = infos.get(month)
        if skip(kind, info, args.force):
            print(f"=== {name}: results exist, skipped\n")
            continue
        if kind == "groops":
            script = write_groops_script(month, info)
            cmd = shlex.split(config.GROOPS) + [str(script)]
        else:
            cmd = command(month, kind, info)
        print(f"=== {name}: {' '.join(cmd)}", flush=True)
        t0 = time.time()
        result = subprocess.run(cmd, cwd=REPO)
        durations.append((name, time.time() - t0))
        if result.returncode != 0:
            raise SystemExit(f"\nstep {name} failed (exit code {result.returncode}); "
                             f"resume with: python run_pipeline.py --start {months[0]} --end {months[-1]} --from {name}")
        if kind == "groops" and not groops_done(info):
            print(f"note: {name} finished, but not all simulation files exist (days without data?)")
        print()

    print("finished:")
    for name, seconds in durations:
        print(f"  {name:<20} {seconds / 60:6.1f} min")


if __name__ == "__main__":
    main()
