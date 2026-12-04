"""Global O2 production and uptake budget behind Figure 9 of the thesis.

Ported from legacy/.../Valerio-2021-Figure-9.py and thesis section 4.5: a
terrestrial budget (C3 and C4 production, photorespiration from von Caemmerer and
Farquhar 1981, terrestrial Mehler reaction) and a marine budget (14C-based
production scaled to O2, plus marine Mehler-like uptake), giving the share of
global O2 uptake taken by each pathway.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class BudgetInputs:
    fc_t: float = 9.4e15          # terrestrial gross carbon production, mol C/yr
    f_c3: float = 0.725
    f_c4: float = 0.275
    pq: float = 1.07              # photosynthetic quotient, mol O2 / mol C
    f_mrt: float = 0.1            # terrestrial Mehler share of terrestrial GOP
    aox_share: float = 0.1        # AOX share of dark respiration (legacy; the thesis text says 10 % of COX)
    co2_ppm: float = 281.0
    pi_pa: float = 0.65
    gamma_star: float = 34.0      # CO2 compensation point, ppm
    fc_m: float = 4.04e15         # marine 14C production, mol C/yr
    c14_gop: float = 0.37         # 14C production / gross O2 production
    f_doc: float = 0.0            # DOC photo-oxidation share of marine uptake, displacing dark respiration


def budget(f_mrm: float, b: BudgetInputs = BudgetInputs(), definition: str = "of_total") -> dict:
    """O2 fluxes (mol/yr) by pathway for a marine Mehler-like fraction f_mrm.

    definition "of_total" (the legacy script): Mehler-like uptake is f_mrm of
    total marine gross O2 production, i.e. it adds f/(1-f) of the base production.
    definition "of_base" (the Figure 10 factor of 1.45): it adds f_mrm of the
    base production.
    """
    drpr = (4.5 / 4) * (b.co2_ppm * b.pi_pa + (7 / 3) * b.gamma_star) / (
        b.co2_ppm * b.pi_pa - b.gamma_star)
    c4 = b.fc_t * b.pq * b.f_c4
    c3 = b.fc_t * b.pq * b.f_c3 * drpr
    mrt = (c3 + c4) * (1 / (1 - b.f_mrt) - 1)
    pr = c3 - c3 / drpr
    gop_t = c3 + c4 + mrt
    base_m = b.fc_m / b.c14_gop
    if definition == "of_total":
        mrm = base_m * (1 / (1 - f_mrm) - 1)
    elif definition == "of_base":
        mrm = base_m * f_mrm
    else:
        raise ValueError(definition)
    gop_m = base_m + mrm
    doc = b.f_doc * gop_m  # uptake equals production at steady state
    dark_t = gop_t - pr - mrt
    dark_m = base_m - doc
    cox_t, aox_t = dark_t * (1 - b.aox_share), dark_t * b.aox_share
    cox_m, aox_m = dark_m * (1 - b.aox_share), dark_m * b.aox_share
    return {
        "terrestrial": {"COX": cox_t, "AOX": aox_t, "PR": pr, "MRt": mrt},
        "marine": {"COX": cox_m, "AOX": aox_m, "MRm": mrm, "DOC": doc},
        "gop_t": gop_t, "gop_m": gop_m, "gop": gop_t + gop_m,
    }


def global_fractions(fl: dict) -> dict:
    """Share of global uptake by pathway, terrestrial and marine combined."""
    tot = fl["gop"]
    out = {}
    for box in ("terrestrial", "marine"):
        for k, v in fl[box].items():
            out[k] = out.get(k, 0.0) + v / tot
    return out


def global_theta(fractions: dict, thetas: dict) -> float:
    """Flux-weighted global theta (thesis section 4.5, first equation)."""
    return sum(f * thetas[k] for k, f in fractions.items() if f)


# Theta sets. "thesis": Table 4 as printed. "legacy_fig9": what the near-final
# Figure 9 script used (theta_PR 0.512, Mehler thetas 0.526 / 0.497, and the
# Rice frame adding 0.004 to every Hebrew value, Mehler included).
THETAS = {
    "thesis": {
        "HU": {"COX": 0.516, "AOX": 0.514, "PR": 0.509, "MRt": 0.525, "MRm": 0.496},
        "RU": {"COX": 0.520, "AOX": 0.518, "PR": 0.513, "MRt": 0.525, "MRm": 0.496},
    },
    "legacy_fig9": {
        "HU": {"COX": 0.516, "AOX": 0.514, "PR": 0.512, "MRt": 0.526, "MRm": 0.497},
        "RU": {"COX": 0.520, "AOX": 0.518, "PR": 0.516, "MRt": 0.530, "MRm": 0.501},
    },
}
