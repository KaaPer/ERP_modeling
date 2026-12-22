"""Runs the complete evaluation and all figures in the order of the README.

Usage:
    python run_all.py                       # everything
    python run_all.py --list                # show the steps
    python run_all.py --from beta_improvement   # resume at a step
    python run_all.py --only compare_all    # one step
    python run_all.py --day-plots           # monthly evaluations with plots for every day (slow; default: example days only)

Every script is started as its own process with the same Python interpreter (python -m <module>,
from the repository root); the run stops at the first failing step and prints how to resume. The months are taken from the day directories
(YYYY-MM-DD) in data_dir. robustness_excluded_days.py does not overwrite its output, so a run that
includes this step needs an empty output_dir or a deleted <output_dir>/robustness/ folder.
"""
import argparse
import re
import subprocess
import sys
import time
from pathlib import Path

from common import config
from evaluation.geometry_statistics import EXAMPLE_DAYS           # example days of the thesis detail figures

REPO = Path(__file__).resolve().parent
DAY_PATTERN = re.compile(r"^\d{4}-\d{2}-\d{2}$")
ROBUSTNESS_FILE = config.OUTPUT_DIR / "robustness" / "acc_daily_stats_excluded.csv"
THESIS_HOUR = "2026-01-15T11:00"           # flux_difference.py, default hour and files
BETA_PERIOD = ("2025-09-01", "2026-08-31")  # beta_angle.py, overview figure


def months_in_data():
    days = sorted(d.name for d in config.DATA_DIR.iterdir() if d.is_dir() and DAY_PATTERN.match(d.name))
    return list(dict.fromkeys(d[:7] for d in days))


def steps(months, day_plots):
    """(name, module, arguments) in the order of the README. Without --day-plots, the monthly
    evaluations plot only the example days (EXAMPLE_DAYS) of the thesis detail figures."""
    plots = [] if day_plots else ["--plot-days", *EXAMPLE_DAYS]
    out = [(f"compare_{m}", "evaluation.compare_erp", ["--month", m, *plots]) for m in months]
    out += [
        ("compare_all", "evaluation.compare_erp", ["--all"]),
        ("geometry", "evaluation.argument_of_latitude", ["--geometry"]),
        ("beta_improvement", "evaluation.beta_improvement", ["--months", *months]),
        ("geometry_statistics", "evaluation.geometry_statistics", []),
        ("aol_acc", "evaluation.argument_of_latitude", []),
        ("aol_erp", "evaluation.argument_of_latitude", ["--comparison", "erp"]),
        ("scale_factor", "evaluation.scale_factor", []),
        ("robustness", "evaluation.robustness_excluded_days", []),
        ("aol_acc_sun", "evaluation.argument_of_latitude", ["--sun-relative"]),
        ("aol_erp_sun", "evaluation.argument_of_latitude", ["--comparison", "erp", "--sun-relative"]),
        ("terminator", "evaluation.terminator_asymmetry", []),
        ("beta_angle", "evaluation.beta_angle", ["--start", BETA_PERIOD[0], "--end", BETA_PERIOD[1]]),
        ("highpass_response", "figures.highpass_response", []),
        ("flux_difference", "figures.flux_difference", ["--hour", THESIS_HOUR]),
    ]
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--from", dest="start", metavar="STEP", help="start at this step")
    parser.add_argument("--only", metavar="STEP", help="run only this step")
    parser.add_argument("--list", action="store_true", help="list the steps and exit")
    parser.add_argument("--day-plots", action="store_true", help="plots for every day in the monthly evaluations")
    args = parser.parse_args()

    months = months_in_data()
    if not months:
        raise SystemExit(f"no day directories (YYYY-MM-DD) in {config.DATA_DIR}")
    todo = steps(months, args.day_plots)
    names = [name for name, _, _ in todo]
    if args.list:
        for name, module, arguments in todo:
            print(f"{name:<22} python -m {module} {' '.join(arguments)}")
        return
    for value in (args.start, args.only):
        if value and value not in names:
            raise SystemExit(f"unknown step {value!r}, see --list")
    if args.only:
        todo = [s for s in todo if s[0] == args.only]
    elif args.start:
        todo = todo[names.index(args.start):]

    if any(name == "robustness" for name, _, _ in todo) and ROBUSTNESS_FILE.exists():
        raise SystemExit(f"{ROBUSTNESS_FILE} exists and would not be overwritten: delete "
                         f"{ROBUSTNESS_FILE.parent} or use an empty output_dir")

    print(f"data   {config.DATA_DIR}\noutput {config.OUTPUT_DIR}\nmonths {', '.join(months)}\n")
    durations = []
    for name, module, arguments in todo:
        cmd = [sys.executable, "-m", module, *arguments]
        print(f"=== {name}: python -m {module} {' '.join(arguments)}", flush=True)
        t0 = time.time()
        result = subprocess.run(cmd, cwd=REPO)
        durations.append((name, time.time() - t0))
        if result.returncode != 0:
            raise SystemExit(f"\nstep {name} failed (exit code {result.returncode}); "
                             f"resume with: python run_all.py --from {name}")
        print()

    print("finished:")
    for name, seconds in durations:
        print(f"  {name:<22} {seconds / 60:6.1f} min")


if __name__ == "__main__":
    main()
