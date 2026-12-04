"""From the thesis as printed to the corrected model, one change at a time.

For each step: D17 of tropospheric O2 against the marine Mehler-like fraction f
(share of total marine gross O2 production), in the Rice and Hebrew frames, and
the f at which each frame meets its own air measurement.

Usage: uv run python -m o2box.steps   (writes outputs/steps.json)
"""
from __future__ import annotations

import json
import pathlib
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np

from . import thesis
from .budget import THETAS, budget, global_fractions, global_theta
from .model import bulk_2021, run
from .update import Inputs, corrected_chemistry, run_corrected

ROOT = pathlib.Path(__file__).resolve().parent.parent
AIR = {"RU": -0.441, "HU": -0.507}   # Wostbrock et al. 2020; Luz and Barkan 2011
F = np.round(np.arange(0, 0.951, 0.05), 3)


def _theta(f, frame, b):
    return global_theta(global_fractions(budget(f, b, "of_total")), THETAS["thesis"][frame])


def _point(args):
    step, f, frame, ctx = args
    if step in ("printed", "stated"):
        b = thesis.BUDGET_AS_PRINTED if step == "printed" else thesis.BUDGET_AS_STATED
        return run(thesis.params(_theta(f, frame, b)))["D17_O2t"]
    if step.startswith("chem_"):
        chem = ctx[step]
        th = _theta(f, frame, thesis.BUDGET_AS_STATED)
        return run(replace(chem, **bulk_2021(th, thesis.ISOEVAP_FINAL)))["D17_O2t"]
    if step.startswith("bio_"):
        chem = ctx["chem_" + step.split("_")[1]]
        inp = Inputs(dark_eps="literal" if step.endswith("literal") else "pinned")
        return run_corrected(f, frame, chem, inp)["D17_O2t"]
    raise KeyError(step)


STEPS = [
    ("printed", "Thesis as printed: 2021 chemistry and biosphere, marine production as Figure 9 used it (14C x 1.07)"),
    ("stated", "Marine production as the thesis text states it (14C / 0.37)"),
    ("chem_co2", "Chemistry corrected, stratosphere retuned to D17 of CO2 = 1.55 permil (the thesis's target)"),
    ("chem_flux", "Chemistry corrected, stratosphere retuned to the D17 flux of CO2 = 4.01e15 (Table 3's other target)"),
    ("bio_co2", "Plus corrected biosphere (pathway-specific isotope effects, budget-consistent land share and production)"),
    ("bio_flux", "Corrected biosphere on the flux-tuned stratosphere"),
    ("bio_flux_literal", "As above, with dark respiration's 18-epsilon from the literature instead of pinned to the bulk"),
]


def crossing(ys, target):
    return thesis.crossing(F, ys, target)


def main():
    base = thesis.params(thesis.THETA_TABLE3)
    ctx = {"chem_co2": corrected_chemistry(base, "co2"), "chem_flux": corrected_chemistry(base, "flux")}
    jobs = [(s, float(f), fr, ctx) for s, _ in STEPS for fr in ("RU", "HU") for f in F]
    with ProcessPoolExecutor() as ex:
        vals = list(ex.map(_point, jobs, chunksize=4))
    it = iter(vals)
    out = {"f": F.tolist(), "air": AIR,
           "chemistry": {k: {"kmif": v.kmif, "tnf": v.tnf} for k, v in ctx.items()}, "steps": []}
    for s, label in STEPS:
        rec = {"id": s, "label": label}
        for fr in ("RU", "HU"):
            ys = [next(it) for _ in F]
            rec[fr] = ys
            rec[f"crossing_{fr}"] = crossing(ys, AIR[fr])
        out["steps"].append(rec)
        print(f"{s:18s} RU {rec['crossing_RU']}  HU {rec['crossing_HU']}  "
              f"f=0: RU {rec['RU'][0]:.3f} HU {rec['HU'][0]:.3f}")
    (ROOT / "outputs").mkdir(exist_ok=True)
    (ROOT / "outputs" / "steps.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
