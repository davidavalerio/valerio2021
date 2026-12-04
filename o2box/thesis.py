"""The thesis runs, as reconstructed.

Each function returns the model output behind one table or figure of the thesis,
with the inputs that reproduce what was printed. Where the printed numbers came
from different inputs than the thesis text states, both are kept and
reference/thesis.json says which matched.
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np

from .budget import THETAS, BudgetInputs, budget, global_fractions, global_theta
from .model import Params, bulk_2021, run

# The calibration that reproduces Table 3 and Figures 7 and 9 as printed: leaf
# water enriched 4.4 permil (the value the thesis text gives) and a global uptake
# theta of 0.5189 (the near-final Figure 6 script's value; the text says 0.5182).
ISOEVAP_FINAL = 1.0044
THETA_TABLE3 = 0.5189
# The near-final script's calibration (leaf water 5 permil), behind the numbers
# quoted in the Results text for Figure 7.
ISOEVAP_LEGACY = 1.005

# Figure 9 as printed is reproduced when marine production is 14C production
# times the photosynthetic quotient (4.32e15 mol O2/yr) and Mehler-like uptake
# is a fraction of total marine production. The text states 14C / 0.37.
BUDGET_AS_PRINTED = BudgetInputs(fc_m=4.04e15 * 1.07, c14_gop=1.0)
BUDGET_AS_STATED = BudgetInputs()


def params(theta, isoevap=ISOEVAP_FINAL, **kw) -> Params:
    return replace(Params(**bulk_2021(theta, isoevap)), **kw)


def table3() -> dict:
    return run(params(THETA_TABLE3))


def figure6(thetas=None, ft=np.linspace(0, 1, 11)) -> dict:
    thetas = thetas or {"RU": 0.5182, "HU": 0.5142}
    return {fr: {"ft": ft.tolist(), "D17": [run(params(th, ft=f))["D17_O2t"] for f in ft]}
            for fr, th in thetas.items()}


def figure7(thetas=np.linspace(0.47, 0.55, 17), isoevap=ISOEVAP_FINAL) -> dict:
    return {"theta": thetas.tolist(),
            "D17": [run(params(t, isoevap))["D17_O2t"] for t in thetas]}


def figure8(fcox=np.linspace(0, 1, 11)) -> dict:
    out = {}
    for fr in ("RU", "HU"):
        th = THETAS["thesis"][fr]
        g = fcox * th["COX"] + (1 - fcox) * th["PR"]
        out[fr] = {"fCOX": fcox.tolist(), "theta": g.tolist(),
                   "D17": [run(params(t))["D17_O2t"] for t in g]}
    return out


def figure9(f_mrm=(0, .1, .2, .3, .4, .5), b=BUDGET_AS_PRINTED, definition="of_total",
            theta_set="thesis") -> dict:
    out = {}
    for fr in ("RU", "HU"):
        th = [global_theta(global_fractions(budget(f, b, definition)), THETAS[theta_set][fr])
              for f in f_mrm]
        out[fr] = {"f_mrm": list(f_mrm), "theta": th,
                   "D17": [run(params(t))["D17_O2t"] for t in th]}
    return out


def crossing(xs, ys, target):
    """x where a monotonic curve ys(xs) reaches target, by linear interpolation;
    None if it never does."""
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    for i in range(len(xs) - 1):
        a, b = ys[i] - target, ys[i + 1] - target
        if a == 0:
            return float(xs[i])
        if a * b < 0:
            return float(xs[i] + (xs[i + 1] - xs[i]) * a / (a - b))
    return float(xs[-1]) if ys[-1] == target else None
