"""How far the inferred Mehler-like fraction moves within the inputs' uncertainties.

Each draw varies the pathway thetas and 18-epsilons, the budget shares, the
stratosphere-to-troposphere D17 flux and the two air measurements together, then
finds the marine Mehler-like fraction f at which each frame meets its own air
value. A draw is classed as "none needed" when the model already lies at or below
air with f = 0, "reached" when air is met at some f up to the grid's end, and
"not reached" otherwise.

Usage: uv run python -m o2box.uncertainty [draws] [thesis|updated]
(writes outputs/uncertainty-<inputs>.json)
"""
from __future__ import annotations

import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np

from . import thesis
from .budget import BudgetInputs
from .update import Inputs, corrected_chemistry, run_corrected

ROOT = pathlib.Path(__file__).resolve().parent.parent
F = np.round(np.arange(0, 0.951, 0.095), 3)
FLUXES = (3.6e15, 4.01e15, 4.4e15)

# Central values and one-sigma (normal) or ranges (uniform). Set from the
# literature review where it gave a newer value; see outputs/update_inputs.md.
CENTRAL = {
    "theta": Inputs().theta,
    "theta_sd": {"COX": 0.001, "AOX": 0.001, "PR": 0.002, "MRt": 0.002, "MRm": 0.004, "DOC": 0.003},
    "eps": Inputs().eps,
    "eps_sd": {"PR": 1.0, "MRt": 2.0, "MRm": 2.0, "DOC": 3.0, "COX": 2.0, "AOX": 3.0},
    "air": {"RU": (-0.441, 0.012), "HU": (-0.507, 0.010)},
    "f_mrt": (0.05, 0.15), "aox_share": (0.05, 0.15), "c14_gop": (0.30, 0.45),
    "flux": (FLUXES[0], FLUXES[-1]), "f_doc": (0.0, 0.0),
}


# Updated from the literature review (outputs/update_inputs.md has the sources):
# Rice-frame respiration theta is the mean of the three Ar-free measurements of
# marine and lake respiration (Ash et al. 2020; Sutherland et al. 2022, two
# strains); Rice-frame air is the Ar-free consensus (Fischer et al. 2021); the
# Hebrew air value spans that laboratory's own two measurements (2005 and 2011,
# on the common scale of Sharp and Wostbrock 2021); DOC photo-oxidation enters
# with the terrestrial-DOC slope and effect (Sutherland et al. 2022) at up to 3 %
# of marine uptake, the photochemical capacity estimate (Andrews et al. 2000).
UPDATED = dict(CENTRAL)
UPDATED["theta"] = {fr: dict(v) for fr, v in CENTRAL["theta"].items()}
UPDATED["theta"]["RU"]["COX"] = 0.5196
UPDATED["theta"]["RU"]["DOC"] = UPDATED["theta"]["HU"]["DOC"] = 0.4993
UPDATED["theta_sd"] = dict(CENTRAL["theta_sd"], DOC=0.0026)
UPDATED["eps"] = dict(CENTRAL["eps"], DOC=9.0)
UPDATED["eps_sd"] = dict(CENTRAL["eps_sd"], DOC=1.0)
UPDATED["air"] = {"RU": (-0.432, 0.010), "HU": ("uniform", -0.507, -0.453)}
UPDATED["f_doc"] = (0.0, 0.03)
INPUT_SETS = {"thesis": CENTRAL, "updated": UPDATED}


def _air(rng, spec):
    return rng.uniform(spec[1], spec[2]) if spec[0] == "uniform" else rng.normal(*spec)


def draw(rng, c=CENTRAL):
    th = {fr: {k: v + rng.normal(0, c["theta_sd"][k]) for k, v in c["theta"][fr].items()}
          for fr in ("RU", "HU")}
    # the frames share the pathway draws where they share a value (Mehler terms, DOC)
    for k in ("MRt", "MRm", "DOC"):
        th["HU"][k] = th["RU"][k]
    eps = {k: max(1.0, v + rng.normal(0, c["eps_sd"][k])) for k, v in c["eps"].items()}
    b = BudgetInputs(f_mrt=rng.uniform(*c["f_mrt"]), aox_share=rng.uniform(*c["aox_share"]),
                     c14_gop=rng.uniform(*c["c14_gop"]))
    return {"theta": th, "eps": eps, "budget": b,
            "air": {fr: _air(rng, c["air"][fr]) for fr in ("RU", "HU")},
            "flux": rng.uniform(*c["flux"]), "f_doc": rng.uniform(*c["f_doc"])}


def _curve(args):
    d, frame, dark, chems = args
    if dark == "2021":  # the thesis's own formulation and chemistry, budget as stated
        from .budget import budget, global_fractions, global_theta
        from .model import run
        return [run(thesis.params(global_theta(global_fractions(budget(float(f), d["budget"], "of_total")),
                                               d["theta"][frame])))["D17_O2t"] for f in F]
    inp = Inputs(theta=d["theta"], eps=d["eps"], budget=d["budget"], dark_eps=dark, f_doc=d["f_doc"])
    # D17 is linear in the stratospheric flux; interpolate between tuned chemistries
    ys = []
    for f in F:
        v = [run_corrected(float(f), frame, ch, inp)["D17_O2t"] for ch in chems]
        ys.append(float(np.interp(d["flux"], FLUXES, v)))
    return ys


def classify(ys, air):
    if ys[0] <= air:
        return "none needed", 0.0
    x = thesis.crossing(F, ys, air)
    return ("reached", x) if x is not None else ("not reached", None)


def main(n=200, inputs="thesis", seed=2021):
    base = thesis.params(thesis.THETA_TABLE3)
    chems = []
    for fl in FLUXES:
        ch = corrected_chemistry(base, "flux")
        if fl != 4.01e15:  # retune to this flux
            from scipy.optimize import brentq
            from .model import run
            tnf = brentq(lambda t: run(replace(ch, tnf=t), 2e5)["xJ"] / fl - 1, 1e-3, 2.0, xtol=1e-6)
            ch = replace(ch, tnf=tnf)
        chems.append(ch)
    rng = np.random.default_rng(seed)
    draws = [draw(rng, INPUT_SETS[inputs]) for _ in range(n)]
    out = {"f": F.tolist(), "n": n, "inputs": inputs, "variants": {}}
    with ProcessPoolExecutor() as ex:
        for dark in ("2021", "pinned", "literal"):
            jobs = [(d, fr, dark, chems) for d in draws for fr in ("RU", "HU")]
            curves = list(ex.map(_curve, jobs, chunksize=2))
            res = []
            for i, d in enumerate(draws):
                row = {}
                for j, fr in enumerate(("RU", "HU")):
                    ys = curves[2 * i + j]
                    row[fr] = dict(zip(("class", "f"), classify(ys, d["air"][fr])))
                res.append(row)
            summary = {}
            for fr in ("RU", "HU"):
                cls = [r[fr]["class"] for r in res]
                fs = [r[fr]["f"] for r in res if r[fr]["class"] == "reached"]
                summary[fr] = {k: cls.count(k) / n for k in ("none needed", "reached", "not reached")}
                if fs:
                    summary[fr]["f_reached_percentiles_5_50_95"] = np.percentile(fs, [5, 50, 95]).tolist()
            both = [r for r in res if r["RU"]["class"] == r["HU"]["class"] == "reached"]
            summary["both_reached_within_0.10"] = (
                sum(abs(r["RU"]["f"] - r["HU"]["f"]) <= 0.10 for r in both) / n)
            out["variants"][dark] = {"summary": summary, "draws": res}
            print(dark, json.dumps(summary, indent=1))
    (ROOT / "outputs").mkdir(exist_ok=True)
    (ROOT / "outputs" / f"uncertainty-{inputs}.json").write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 200, sys.argv[2] if len(sys.argv) > 2 else "thesis")
