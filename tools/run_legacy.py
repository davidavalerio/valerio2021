"""Run a legacy script as it stands, changing only how much it writes.

The legacy scripts ask odeint for a row every 0.1 year over 1,000,000 years
(about 2 GB per solve). Here the same solve reports only the years in
OUTPUT_TIMES; the solver, tolerances, equations and parameters are untouched.
It is for the steady-state scripts (the base model and Figures 6-10); scripts
that report a transient history, such as the anthropogenic-CO2 and halved-NPP
runs, need their own output times and are not run this way.
Excel export is skipped and figures are saved into legacy-outputs/.

The scripts date from 2019-2021 and need the pandas 1.x behaviour of that era,
so they run in their own environment (tools/legacy-requirements.txt, Python 3.11):

  uv run --no-project --python 3.11 --with-requirements tools/legacy-requirements.txt \
      python tools/run_legacy.py <script.py> [label]
"""
import json
import pathlib
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "legacy-outputs"
OUTPUT_TIMES = "np.array([0.0, 1e4, 1e5, 2e5, 5e5, 999999.9])"

script = pathlib.Path(sys.argv[1]).resolve()
label = sys.argv[2] if len(sys.argv) > 2 else script.stem
src = script.read_text()
n_grid = src.count("np.arange(0, 10e5, 0.1)")
src = src.replace("np.arange(0, 10e5, 0.1)", OUTPUT_TIMES)

# Skip spreadsheet export (pandas no longer has writer.save()).
lines = []
for line in src.splitlines():
    s = line.strip()
    if "ExcelWriter" in s or s.startswith("writer.save") or ".to_excel(" in s:
        line = line[: len(line) - len(line.lstrip())] + "pass"
    lines.append(line)
src = "\n".join(lines)

saved = []
def _savefig(name, *a, **k):
    path = OUT / f"{label}__{pathlib.Path(name).name}"
    k["dpi"] = 150
    plt.gcf().savefig(path, *a, **k)
    saved.append(str(path.relative_to(ROOT)))
plt.savefig = _savefig
plt.show = lambda *a, **k: None

ns = {"__name__": "__main__", "__file__": str(script)}
t0 = time.time()
exec(compile(src, str(script), "exec"), ns)
elapsed = time.time() - t0

def tolist(v):
    if isinstance(v, (pd.DataFrame, pd.Series)):
        return json.loads(v.to_json())
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, list):
        return [tolist(x) for x in v]
    if isinstance(v, (np.floating, np.integer)):
        return v.item()
    return v

keep = {}
for name in ("isotopes", "fracflux", "sol", "fracfluxsol", "tGA", "tGAall", "ftx", "fMRm"):
    if name in ns:
        try:
            keep[name] = tolist(ns[name])
        except Exception as e:  # record, don't fail
            keep[name] = f"unserializable: {e}"
record = {"script": str(script.relative_to(ROOT)), "time_grid_replacements": n_grid,
          "output_times": OUTPUT_TIMES, "seconds": round(elapsed, 1),
          "figures": saved, "values": keep}
(OUT / f"{label}.json").write_text(json.dumps(record, indent=1, default=str))
print(json.dumps({k: record[k] for k in ("script", "seconds", "figures")}, indent=1))
