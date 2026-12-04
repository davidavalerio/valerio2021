"""The corrected formulation and the update runs.

Corrected chemistry: the two isotope-bookkeeping errors fixed (model.Params
co2_two_oxygens and o3_o1d_heavy_full) and the stratosphere retuned the thesis's
own way (alpha MIF to the D17 of stratospheric O3, the transport normalization
factor to the D17 of stratospheric CO2).

Corrected biosphere: each uptake pathway in its own box with its own 18-epsilon
and theta, weighted by the flux budget of budget.py (marine Mehler-like uptake in
the marine box only); the share of production on land and the size of global
production follow the budget instead of staying fixed; photosynthetic O2 carries
the leaf-water and marine photosynthetic enrichments with their own exponents.
Dark respiration's 18-epsilon in each box is set so that the box's flux-weighted
mean equals the bulk value the thesis used (Luz et al. 2014), because that bulk is
an observation of the real biosphere, whatever its Mehler-like share; the
leaf-water enrichment is then retuned to hold the d18O of tropospheric O2 on
target. A second variant ("literal") takes dark respiration's 18-epsilon from the
literature instead and lets the retuned leaf water absorb the difference.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np
from scipy.optimize import brentq

from .budget import BudgetInputs, budget
from .model import Params, Pathway, Source, run

ALPHA_T_BULK = 1 / 1.01695   # thesis: terrestrial uptake, net of leaf-water/air equilibrium
ALPHA_M_BULK = 1 / 1.025     # thesis: marine uptake, surface and deep ocean (Luz et al. 2014)
ISOPHOTO = 1.003389          # thesis: marine photosynthetic O2 enrichment
THETA_PHOTO = 0.525          # thesis script (defined, unused in 2021)


@dataclass(frozen=True)
class Inputs:
    """Per-pathway isotope effects and the budget. eps in permil (18-epsilon as
    1000(1 - 18alpha)); theta per laboratory frame."""
    theta: dict = field(default_factory=lambda: {
        "RU": {"COX": 0.520, "AOX": 0.518, "PR": 0.513, "MRt": 0.525, "MRm": 0.496, "DOC": 0.499},
        "HU": {"COX": 0.516, "AOX": 0.514, "PR": 0.509, "MRt": 0.525, "MRm": 0.496, "DOC": 0.499},
    })
    eps: dict = field(default_factory=lambda: {
        "PR": 21.4,      # 2:1 Rubisco oxygenase (21.3) and glycolate oxidase (21.5), thesis
        "MRt": 10.8,     # Helman et al. 2005, spinach thylakoids (thesis section 5.3)
        "MRm": 9.6,      # Helman et al. 2005, Synechocystis (thesis section 5.3)
        "DOC": 10.0,     # placeholder until a measured value is set
        "COX": 19.0,     # literal variant only
        "AOX": 27.0,     # literal variant only
    })
    aox_over_cox_eps: float = 27.0 / 19.0   # kept when dark respiration is scaled
    budget: BudgetInputs = BudgetInputs()   # DOC photo-oxidation share is budget.f_doc
    d18_target: float = 23.761  # Wostbrock et al. 2020 (thesis target)
    flux_target: float = 4.01e15  # stratosphere-to-troposphere D17 flux of CO2 (thesis Table 3)
    dark_eps: str = "pinned"    # "pinned" or "literal"


def corrected_chemistry(base: Params = Params(), target: str = "co2") -> Params:
    """Fix the chemistry and retune alpha MIF to the D17 of stratospheric O3 (29
    permil) and the transport normalization factor to one of the thesis's two
    stratospheric CO2 targets: target "co2", its D17 (1.55 permil, the thesis's
    choice), or target "flux", the D17 flux of CO2 from stratosphere to
    troposphere (4.01e15 permil mol/yr, Table 3). A one-box stratosphere cannot
    meet both: with the exchange rate fixed at 1/yr, a D17 of 1.55 permil implies
    a flux near 7.4e15, as the thesis's Table 3 shows."""
    p = replace(base, co2_two_oxygens=True, o3_o1d_heavy_full=True)
    key, goal = ("D17_CO2s", 1.55) if target == "co2" else ("xJ", 4.01e15)
    for _ in range(4):  # the two tunings interact weakly; alternate until settled
        kmif = brentq(lambda k: run(replace(p, kmif=k), 2e5)["D17_O3s"] - 29.0, 1.01, 1.15, xtol=1e-6)
        p = replace(p, kmif=kmif)
        tnf = brentq(lambda t: run(replace(p, tnf=t), 2e5)[key] / goal - 1, 1e-4, 2.0, xtol=1e-7)
        p = replace(p, tnf=tnf)
    return p


def _box(fluxes: dict, frame: str, inp: Inputs, bulk_alpha: float) -> tuple:
    th = inp.theta[frame]
    tot = sum(fluxes.values())
    w = {k: v / tot for k, v in fluxes.items() if v > 0}
    eps = {k: inp.eps[k] for k in w if k not in ("COX", "AOX")}
    dark = w.get("COX", 0) + w.get("AOX", 0)
    if inp.dark_eps == "pinned":
        target = 1000 * (1 - bulk_alpha)
        other = sum(w[k] * eps[k] for k in eps)
        r = inp.aox_over_cox_eps
        e_cox = (target - other) / (w.get("COX", 0) + r * w.get("AOX", 0))
        eps["COX"], eps["AOX"] = e_cox, r * e_cox
    else:
        eps["COX"], eps["AOX"] = inp.eps["COX"], inp.eps["AOX"]
    return tuple(Pathway(k, w[k], 1 - eps[k] / 1000, th[k]) for k in w)


def corrected_params(f_mrm: float, frame: str, chem: Params, inp: Inputs = Inputs(),
                     isoevap: float = 1.0044) -> Params:
    fl = budget(f_mrm, inp.budget, "of_total")
    marine = fl["marine"]
    gop_t, gop = fl["gop_t"], fl["gop"]
    return replace(
        chem,
        ft=gop_t / gop,
        gppx=gop / (chem.k21 * chem.o2_b0),  # the model's production at gppx = 1
        uptake_t=_box(fl["terrestrial"], frame, inp, ALPHA_T_BULK),
        uptake_m=_box(marine, frame, inp, ALPHA_M_BULK),
        source_t=Source(isoevap, chem.theta_evap),
        source_m=Source(ISOPHOTO, THETA_PHOTO),
        isoevap=isoevap,
    )


class CalibrationError(RuntimeError):
    """No leaf-water enrichment and transport factor meet both targets."""


def _secant(fn, x0, x1, target, tol, maxit=12):
    """Solve fn(x) = target by the secant method; returns (x, result)."""
    r0, r1 = fn(x0), fn(x1)
    for _ in range(maxit):
        g0, g1 = r0[0] - target, r1[0] - target
        if abs(g1) <= tol:
            return x1, r1[1]
        if g1 == g0:
            break
        x0, x1, r0 = x1, x1 - g1 * (x1 - x0) / (g1 - g0), r1
        if not np.isfinite(x1) or x1 <= 0:
            break
        r1 = fn(x1)
    raise CalibrationError(f"no solution near {x1}")


def run_corrected(f_mrm: float, frame: str, chem: Params, inp: Inputs = Inputs(),
                  flux_target: float | None = None) -> dict:
    """Run with two calibrations held at every point: the leaf-water enrichment
    set so d18O of tropospheric O2 equals its measured value, and the transport
    factor set so the stratosphere-to-troposphere D17 flux of CO2 equals its
    estimate (both move as the biosphere changes). Raises CalibrationError when
    the two cannot be met together."""
    flux = inp.flux_target if flux_target is None else flux_target

    def at_tnf(tnf):
        def d18(ln_iso):
            out = run(corrected_params(f_mrm, frame, replace(chem, tnf=tnf), inp, float(np.exp(ln_iso))))
            return out["d18_O2t"], out
        ln_iso, out = _secant(d18, np.log(1.0044), np.log(1.0064), inp.d18_target, 0.002)
        out["leaf_water_permil"] = 1000 * (np.exp(ln_iso) - 1)
        out["tnf"] = tnf
        return out["xJ"] / flux, out

    _, out = _secant(at_tnf, chem.tnf, chem.tnf * 1.1, 1.0, 0.001)
    return out
