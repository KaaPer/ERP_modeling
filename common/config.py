"""Local directories of all scripts, read from config.json in the repository root.

config.json (copy config.example.json and adapt):
    data_dir         root of the input data and the GROOPS day directories (DataDir in the GROOPS script)
    output_dir       root of all results (figures, tables, csv files)
    groops           command that runs GROOPS, e.g. "groops" or "mpiexec -n 8 groops" (run_pipeline.py only)
    groops_data_dir  GROOPS data directory (groopsDataDir in the GROOPS script; run_pipeline.py only)

Relative paths are relative to the repository root, "~" is expanded. Use forward slashes, also on Windows.
The subdirectories below data_dir are fixed, as in groops/erp_model_loop_all.xml.
"""
import json
from pathlib import Path

CONFIG_FILE = Path(__file__).resolve().parent.parent / "config.json"   # repository root
KEYS = ("data_dir", "output_dir")             # required
OPTIONAL_KEYS = ("groops", "groops_data_dir")  # needed by run_pipeline.py only


def _load():
    if not CONFIG_FILE.exists():
        raise SystemExit(f"{CONFIG_FILE} not found: copy config.example.json to config.json and set the paths")
    with open(CONFIG_FILE, encoding="utf-8") as f:
        cfg = json.load(f)
    missing = [k for k in KEYS if k not in cfg]
    if missing:
        raise SystemExit(f"{CONFIG_FILE}: missing keys {', '.join(missing)}")
    paths = {}
    for k in (*KEYS, "groops_data_dir"):
        if k in cfg:
            p = Path(cfg[k]).expanduser()
            paths[k] = p if p.is_absolute() else (CONFIG_FILE.parent / p).resolve()
    paths["groops"] = cfg.get("groops")
    return paths


_paths = _load()
DATA_DIR = _paths["data_dir"]            # GROOPS day directories <YYYY-MM-DD>/, flux files *_sw.dat, *_lw.dat
OUTPUT_DIR = _paths["output_dir"]        # results
ERA5_DIR = DATA_DIR / "ERA5"             # merged ERA5 netCDF per month
CERES_DIR = DATA_DIR / "CERES"           # CERES SYN1deg-1H netCDF per month
ORBIT_DIR = DATA_DIR / "Orbit"           # GRACEFO-1_reducedDynamicOrbit_<date>.txt
ATTITUDE_DIR = DATA_DIR / "Attitude"     # GRACEFO-1_attitude_<date>.txt
ACC_DIR = DATA_DIR / "Grace_Acc"         # gracefo1_accelerometer_<YYYY-MM>.dat (calibrated, provided manually)
GROOPS = _paths["groops"]                # GROOPS command, None if not set
GROOPS_DATA_DIR = _paths.get("groops_data_dir")   # None if not set
