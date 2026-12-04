"""The Valerio 2021 box model of the oxygen triple-isotope budget of tropospheric O2.

One parameterized version of the near-final thesis script
(legacy/.../Valerio-2021-Close-to-Final-Split-Biosphere-Model.py). The reaction
network, rate constants and isotope bookkeeping are carried over term for term;
what changes is that every input is a field of `Params`, and that O2 uptake and
the photosynthetic O2 source are described per box so that the corrected
formulation (each uptake pathway with its own fractionation) can run on the same
chemistry.

Notation follows the legacy code: Q is 18O, X is 17O; suffix s is stratosphere,
t troposphere, b biosphere. Reaction numbers K1-K55 follow Young et al. (2014)
and the legacy script.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

import sys

import numpy as np
from scipy.integrate import odeint, solve_ivp

SPECIES = ["Os", "Xs", "O1Ds", "Qs", "X1Ds", "Q1Ds", "O2s", "OXs", "OQs",
           "CO2s", "COXs", "COQs", "O3s", "OOXs", "OOQs", "O2t", "OQt", "OXt",
           "CO2t", "COQt", "COXt", "O2b", "OQb", "OXb"]
IDX = {s: i for i, s in enumerate(SPECIES)}

SECYEAR = 31536000.0
AVO = 6.0221409e23
R18_VSMOW = 0.0020052
R17_VSMOW = 0.0003799


@dataclass(frozen=True)
class Pathway:
    """One O2 uptake pathway inside a biosphere box.

    weight: share of the box's O2 uptake flux.
    alpha18: 18O/16O fractionation factor of the uptake (product/reactant, < 1).
    theta: ln(17alpha) / ln(18alpha).
    """
    name: str
    weight: float
    alpha18: float
    theta: float


@dataclass(frozen=True)
class Source:
    """Isotopic composition of photosynthetic O2 relative to VSMOW.

    enrich18: 18R(source) / 18R(VSMOW); theta: exponent giving the 17O enrichment.
    The 2021 formulation keeps the source at VSMOW (enrich18 = 1) and folds the
    leaf-water and photosynthetic enrichments into the uptake fractionation.
    """
    enrich18: float = 1.0
    theta: float = 0.528


@dataclass(frozen=True)
class Params:
    # Fraction of global gross O2 production (and uptake) in the terrestrial box.
    ft: float = 0.6
    # Global gross production multiplier (legacy GPPx); scales photosynthesis and
    # uptake together, which keeps O2 at 21 % while changing its turnover time.
    gppx: float = 1.0
    k12: float = 0.0008         # respiration rate constant, 1/yr
    k21: float = 0.001653       # photosynthesis rate constant, 1/yr
    k41: float = 1.0            # stratosphere -> troposphere mixing, 1/yr
    # Uptake and source per box. Defaults are the 2021 formulation with the
    # near-final script's values (tGA 0.520, leaf water 5 permil).
    uptake_t: tuple = (Pathway("bulk", 1.0, (1 / 1.005) * (1 / 1.01695), 0.520),)
    uptake_m: tuple = (Pathway("bulk", 1.0, (1 / 1.003389) * (1 / 1.025), 0.520),)
    source_t: Source = Source()
    source_m: Source = Source()
    # CO2-H2O exchange
    alpha_co2_h2o: float = 1.041
    isoevap: float = 1.005      # leaf-water 18O enrichment applied to CO2 exchange
    theta_evap: float = 0.5154
    theta_equil: float = 0.528  # reference slope, also CO2-H2O equilibrium
    turnover_t: float = 1.0     # yr, CO2 oxygen turnover vs terrestrial water
    turnover_m: float = 1.0     # yr, vs marine water
    # Stratosphere
    kmif: float = 1.065         # mass-independent enhancement of O3 formation
    tnf: float = 0.027          # transport normalization factor on CO2 + O(1D)
    o1d_co2_branch: float = 1 / 3   # share of CO2+O(1D) that returns the heavy atom to O
    temperature: float = 220.0
    number_density: float = 8.3e17
    o1d_exchange: bool = False  # legacy sets K40, K42 (O2 + heavy O(1D) exchange) to 0
    # Two isotope-bookkeeping errors in the 2021 chemistry, kept by default so the
    # thesis reproduces; set both True for the corrected chemistry.
    # co2_two_oxygens: the 2021 code counts CO2 as having one exchangeable oxygen
    # (COQ/CO2 = R), as Young et al. 2014 did, but the thesis's 1/3 : 2/3 branching
    # for CO2 + O(1D) assumes two (COQ/CO2 = 2R). The mismatch acts as a spurious
    # isotope pump with a slope of 1.
    co2_two_oxygens: bool = False
    # o3_o1d_heavy_full: the 2021 code runs OOQ + O(1D) -> O2 + OQ (and the 17O and
    # Q(1D) analogues, K25-K28) at half the rate of O3 + O(1D) -> O2 + O2, so heavy
    # ozone and heavy O(1D) are destroyed more slowly than light.
    o3_o1d_heavy_full: bool = False
    # Reservoir sizes and initial state
    air_s: float = 1.8e19
    vol_s: float = 2.8e25
    co2_s0: float = 4.8e15
    co2_t0: float = 4.8e16
    o2_b0: float = 1.83e19


def bulk_2021(theta: float, isoevap: float = 1.005) -> dict:
    """Uptake for the 2021 formulation: one global theta on each box's bulk alpha."""
    return dict(
        uptake_t=(Pathway("bulk", 1.0, (1 / isoevap) * (1 / 1.01695), theta),),
        uptake_m=(Pathway("bulk", 1.0, (1 / 1.003389) * (1 / 1.025), theta),),
        isoevap=isoevap,
    )


def _tomol(cm3s, p):
    return cm3s * SECYEAR * (AVO / p.vol_s)


def rate_constants(p: Params) -> np.ndarray:
    """K[1..55] in the legacy units (1/yr or 1/(yr mol)); K[0] unused."""
    T = p.temperature
    K = np.zeros(56)
    lpk = lambda ko298, n: ko298 * (T / 298) ** (-n)
    arr = lambda A, ER: A * np.exp(-ER / T)
    K[1] = K[2] = K[3] = 1.109e-12 * SECYEAR
    k4i = lpk(6.1e-34, 2.4) * p.number_density
    K[4] = _tomol(k4i, p)
    K[5] = K[6] = K[7] = K[8] = p.kmif * _tomol(k4i, p)
    j3 = 2.96e-4 * SECYEAR
    K[9], K[10], K[11], K[12], K[13] = j3, j3 / 3, 2 * j3 / 3, j3 / 3, 2 * j3 / 3
    j4 = 5.01e-4 * SECYEAR
    K[14], K[15], K[16], K[17], K[18] = j4, j4 / 3, 2 * j4 / 3, j4 / 3, 2 * j4 / 3
    k19 = _tomol(arr(8e-12, 2060), p)
    K[19:24] = k19
    k24 = _tomol(arr(2.4e-10, 0), p)
    K[24] = k24
    K[25:29] = k24 if p.o3_o1d_heavy_full else k24 / 2
    K[29] = k24 / 2
    K[30:38] = k24 / 4
    k38 = _tomol(arr(3.3e-11, -55), p) * ((0.78 + 0.21) / 0.21)
    K[38] = K[39] = K[41] = k38
    K[40] = K[42] = k38 if p.o1d_exchange else 0.0
    k43 = _tomol(2.7e-12 * (300 / T) ** 0.9, p)
    K[43], K[44], K[45], K[46] = k43, k43 / 2, k43, k43 / 2
    k47 = _tomol(arr(7.5e-11, -115), p) * p.tnf
    b = p.o1d_co2_branch
    K[47] = k47
    K[48], K[49], K[50], K[51] = k47 * b, k47 * (1 - b), k47 * b, k47 * (1 - b)
    K[52], K[53], K[54], K[55] = k47 * b, k47 * (1 - b), k47 * b, k47 * (1 - b)
    return K


def _uptake_factors(path):
    """Effective 18O and 17O uptake factors of a box (flux-weighted)."""
    w = np.array([q.weight for q in path])
    a18 = np.array([q.alpha18 for q in path])
    th = np.array([q.theta for q in path])
    w = w / w.sum()
    return float(np.sum(w * a18)), float(np.sum(w * a18 ** th))


class Model:
    def __init__(self, p: Params, K=None):
        """K: optional array of the 55 stratospheric rate constants (index 1-55)
        to use instead of those computed from p, e.g. Young et al.'s own."""
        self.p = p
        self.K = rate_constants(p) if K is None else np.asarray(K, float)
        g = p.gppx
        self.k12t, self.k12m = p.ft * p.k12 * g, (1 - p.ft) * p.k12 * g
        self.k21t, self.k21m = p.ft * p.k21 * g, (1 - p.ft) * p.k21 * g
        self.k41, self.k14 = p.k41, p.k41 / 10
        self.ut18, self.ut17 = _uptake_factors(p.uptake_t)
        self.um18, self.um17 = _uptake_factors(p.uptake_m)
        self.st18 = p.source_t.enrich18
        self.st17 = p.source_t.enrich18 ** p.source_t.theta
        self.sm18 = p.source_m.enrich18
        self.sm17 = p.source_m.enrich18 ** p.source_m.theta
        # CO2-H2O exchange rate constants (legacy kr9-kr12)
        a, ev, te, tv = p.alpha_co2_h2o, p.isoevap, p.theta_equil, p.theta_evap
        self.kr10t, self.kr10m = 1 / p.turnover_t, 1 / p.turnover_m
        n = 2 if p.co2_two_oxygens else 1
        self.kr9t = self.kr10t * a * ev * R18_VSMOW * n
        self.kr9m = self.kr10m * a * R18_VSMOW * n
        self.kr12t, self.kr12m = self.kr10t, self.kr10m
        self.kr11t = self.kr12t * a ** te * ev ** tv * R17_VSMOW * n
        self.kr11m = self.kr12m * a ** te * R17_VSMOW * n

    def initial_state(self) -> np.ndarray:
        p = self.p
        c = 2 if p.co2_two_oxygens else 1
        nO = {"Os": 1, "O1Ds": 1, "O2s": 2, "CO2s": c, "O3s": 3, "O2t": 2, "CO2t": c, "O2b": 2}

        def frac(key, r):  # legacy xxZ: isotopologue fraction at VSMOW
            k = nO[key]
            return k * r / (k * R18_VSMOW + k * R17_VSMOW + 1)
        tot = {"Os": 1, "O1Ds": 1, "O2s": 1, "CO2s": p.co2_s0, "O3s": 1, "O2t": 1,
               "CO2t": p.co2_t0, "O2b": p.o2_b0}
        heavy = {"Os": ("Qs", "Xs"), "O1Ds": ("Q1Ds", "X1Ds"), "O2s": ("OQs", "OXs"),
                 "CO2s": ("COQs", "COXs"), "O3s": ("OOQs", "OOXs"), "O2t": ("OQt", "OXt"),
                 "CO2t": ("COQt", "COXt"), "O2b": ("OQb", "OXb")}
        y = np.zeros(len(SPECIES))
        for key, (q, x) in heavy.items():
            y[IDX[q]] = frac(key, R18_VSMOW) * tot[key]
            y[IDX[x]] = frac(key, R17_VSMOW) * tot[key]
            y[IDX[key]] = tot[key] - y[IDX[q]] - y[IDX[x]]
        return y

    def rhs(self, y, t=0.0):
        K = self.K
        (Os, Xs, O1Ds, Qs, X1Ds, Q1Ds, O2s, OXs, OQs, CO2s, COXs, COQs, O3s, OOXs,
         OOQs, O2t, OQt, OXt, CO2t, COQt, COXt, O2b, OQb, OXb) = y
        k41, k14 = self.k41, self.k14
        k12t, k12m, k21t, k21m = self.k12t, self.k12m, self.k21t, self.k21m

        dOs = (2*K[1]*O2s + K[2]*OQs + K[3]*OXs + K[9]*O3s + K[11]*OOQs + K[13]*OOXs
               + 2*K[29]*O3s*O1Ds + K[30]*OOQs*O1Ds + 2*K[31]*OOQs*O1Ds + K[32]*OOXs*O1Ds
               + 2*K[33]*OOXs*O1Ds + K[34]*O3s*Q1Ds + 2*K[35]*O3s*Q1Ds + K[36]*O3s*X1Ds
               + 2*K[37]*O3s*X1Ds + K[38]*O2s*O1Ds + K[40]*O2s*Q1Ds + K[42]*O2s*X1Ds
               + K[43]*O2s*Qs + K[45]*O2s*Xs + K[47]*CO2s*O1Ds + K[49]*CO2s*Q1Ds
               + K[51]*COQs*O1Ds + K[53]*CO2s*X1Ds + K[55]*COXs*O1Ds
               - Os*(K[4]*O2s + K[7]*OQs + K[8]*OXs + K[19]*O3s + K[20]*OOQs + K[21]*OOXs
                     + K[44]*OQs + K[46]*OXs))
        dXs = (K[3]*OXs + K[12]*OOXs + K[32]*OOXs*O1Ds + K[36]*O3s*X1Ds + K[41]*O2s*X1Ds
               + K[46]*OXs*Os + K[52]*CO2s*X1Ds + K[54]*COXs*O1Ds
               - Xs*(K[6]*O2s + K[23]*O3s + K[45]*O2s))
        dQs = (K[2]*OQs + K[10]*OOQs + K[30]*OOQs*O1Ds + K[34]*O3s*Q1Ds + K[39]*O2s*Q1Ds
               + K[44]*OQs*Os + K[48]*CO2s*Q1Ds + K[50]*COQs*O1Ds
               - Qs*(K[5]*O2s + K[22]*O3s + K[43]*O2s))
        dO1Ds = (K[14]*O3s + K[16]*OOQs + K[18]*OOXs
                 - O1Ds*(K[24]*O3s + K[25]*OOQs + K[26]*OOXs + K[29]*O3s + K[30]*OOQs
                         + K[31]*OOQs + K[32]*OOXs + K[33]*OOXs + K[38]*O2s + K[47]*CO2s
                         + K[50]*COQs + K[51]*COQs + K[54]*COXs + K[55]*COXs))
        dX1Ds = (K[17]*OOXs
                 - X1Ds*(K[28]*O3s + K[36]*O3s + K[37]*O3s + K[41]*O2s + K[42]*O2s
                         + K[52]*CO2s + K[53]*CO2s))
        dQ1Ds = (K[15]*OOQs
                 - Q1Ds*(K[27]*O3s + K[34]*O3s + K[35]*O3s + K[39]*O2s + K[40]*O2s
                         + K[48]*CO2s + K[49]*CO2s))
        dO2s = (K[9]*O3s + K[10]*OOQs + K[12]*OOXs + K[14]*O3s + K[15]*OOQs + K[17]*OOXs
                + 2*K[19]*O3s*Os + K[20]*OOQs*Os + K[21]*OOXs*Os + K[22]*O3s*Qs
                + K[23]*O3s*Xs + 2*K[24]*O3s*O1Ds + K[25]*OOQs*O1Ds + K[26]*OOXs*O1Ds
                + K[27]*O3s*Q1Ds + K[28]*O3s*X1Ds + K[29]*O3s*O1Ds + K[30]*OOQs*O1Ds
                + K[32]*OOXs*O1Ds + K[34]*O3s*Q1Ds + K[36]*O3s*X1Ds + K[38]*O2s*O1Ds
                + K[39]*O2s*Q1Ds + K[41]*O2s*X1Ds + K[44]*OQs*Os + K[46]*OXs*Os + k14*O2t
                - O2s*(K[1] + K[4]*Os + K[5]*Qs + K[6]*Xs + K[38]*O1Ds + K[39]*Q1Ds
                       + K[40]*Q1Ds + K[41]*X1Ds + K[42]*X1Ds + K[43]*Qs + K[45]*Xs + k41))
        dOXs = (K[13]*OOXs + K[18]*OOXs + K[21]*OOXs*Os + K[23]*O3s*Xs + K[26]*OOXs*O1Ds
                + K[28]*O3s*X1Ds + K[33]*OOXs*O1Ds + K[37]*O3s*X1Ds + K[42]*O2s*X1Ds
                + K[45]*O2s*Xs + k14*OXt
                - OXs*(K[3] + K[8]*Os + K[46]*Os + k41))
        dOQs = (K[11]*OOQs + K[16]*OOQs + K[20]*OOQs*Os + K[22]*O3s*Qs + K[25]*OOQs*O1Ds
                + K[27]*O3s*Q1Ds + K[31]*OOQs*O1Ds + K[35]*O3s*Q1Ds + K[40]*O2s*Q1Ds
                + K[43]*O2s*Qs + k14*OQt
                - OQs*(K[2] + K[7]*Os + K[44]*Os + k41))
        dCO2s = (K[47]*CO2s*O1Ds + K[48]*CO2s*Q1Ds + K[50]*COQs*O1Ds + K[52]*CO2s*X1Ds
                 + K[54]*COXs*O1Ds + k14*CO2t
                 - CO2s*(K[47]*O1Ds + K[48]*Q1Ds + K[49]*Q1Ds + K[52]*X1Ds + K[53]*X1Ds + k41))
        dCOXs = K[53]*CO2s*X1Ds + K[55]*COXs*O1Ds + k14*COXt - COXs*(K[54]*O1Ds + K[55]*O1Ds + k41)
        dCOQs = K[49]*CO2s*Q1Ds + K[51]*COQs*O1Ds + k14*COQt - COQs*(K[50]*O1Ds + K[51]*O1Ds + k41)
        dO3s = (K[4]*O2s*Os
                - O3s*(K[9] + K[14] + K[19]*Os + K[22]*Qs + K[23]*Xs + K[24]*O1Ds + K[27]*Q1Ds
                       + K[28]*X1Ds + K[29]*O1Ds + K[34]*Q1Ds + K[35]*Q1Ds + K[36]*X1Ds
                       + K[37]*X1Ds))
        dOOXs = (K[6]*O2s*Xs + K[8]*OXs*Os
                 - OOXs*(K[12] + K[13] + K[17] + K[18] + K[21]*Os + K[26]*O1Ds + K[32]*O1Ds
                         + K[33]*O1Ds))
        dOOQs = (K[5]*O2s*Qs + K[7]*OQs*Os
                 - OOQs*(K[10] + K[11] + K[15] + K[16] + K[20]*Os + K[25]*O1Ds + K[30]*O1Ds
                         + K[31]*O1Ds))
        # Troposphere: photosynthetic source from the (fixed) biosphere pool, with
        # each box's source composition; uptake with each box's effective factors.
        dO2t = k41*O2s + (k21t + k21m)*O2b - O2t*(k12t + k12m + k14)
        dOXt = (k41*OXs + (k21t*self.st17 + k21m*self.sm17)*OXb
                - OXt*(k12t*self.ut17 + k12m*self.um17 + k14))
        dOQt = (k41*OQs + (k21t*self.st18 + k21m*self.sm18)*OQb
                - OQt*(k12t*self.ut18 + k12m*self.um18 + k14))
        kr9t, kr9m, kr10t, kr10m = self.kr9t, self.kr9m, self.kr10t, self.kr10m
        kr11t, kr11m, kr12t, kr12m = self.kr11t, self.kr11m, self.kr12t, self.kr12m
        dCO2t = ((kr10t + kr10m)*COQt + (kr12t + kr12m)*COXt + k41*CO2s
                 - CO2t*(kr9t + kr9m + kr11t + kr11m + k14))
        dCOXt = (kr11t + kr11m)*CO2t + k41*COXs - COXt*(kr12t + kr12m + k14)
        dCOQt = (kr9t + kr9m)*CO2t + k41*COQs - COQt*(kr10t + kr10m + k14)
        return np.array([dOs, dXs, dO1Ds, dQs, dX1Ds, dQ1Ds, dO2s, dOXs, dOQs, dCO2s,
                         dCOXs, dCOQs, dO3s, dOOXs, dOOQs, dO2t, dOQt, dOXt, dCO2t,
                         dCOQt, dCOXt, 0.0, 0.0, 0.0])

    def integrate(self, t_end=1e6, times=None, y0=None):
        """Integrate from the legacy initial state (an atmosphere with no O2)."""
        y0 = self.initial_state() if y0 is None else y0
        times = np.array([0.0, t_end]) if times is None else np.asarray(times)
        y, info = odeint(self.rhs, y0, times, mxstep=1000000, full_output=True)
        if info["message"] == "Integration successful.":
            return y
        # The solver gave up on a step somewhere (it happens for a handful of
        # parameter sets). Rerun with tighter tolerances, then with a different
        # stiff method, and refuse to return an answer neither gets cleanly.
        print(f"integration retried: {info['message']}", file=sys.stderr)
        y, info = odeint(self.rhs, y0, times, mxstep=1000000, full_output=True, rtol=1e-10, atol=1e-6)
        if info["message"] == "Integration successful.":
            return y
        sol = solve_ivp(lambda t, v: self.rhs(v, t), (times[0], times[-1]), y0, method="BDF",
                        t_eval=times, rtol=1e-8, atol=1e-6)
        if sol.success:
            return sol.y.T
        raise RuntimeError(f"integration failed: {info['message']} / {sol.message}")



def diagnostics(y, p: Params) -> dict:
    """Isotope ratios, delta values (linearized, permil vs VSMOW), Delta'17O,
    mole fractions and the stratosphere-troposphere Delta'17O flux of CO2."""
    v = dict(zip(SPECIES, y))
    c = 2 if p.co2_two_oxygens else 1
    nO = {"Os": 1, "O1Ds": 1, "O2s": 2, "CO2s": c, "O3s": 3, "O2t": 2, "CO2t": c}
    rare = {"Os": ("Qs", "Xs"), "O1Ds": ("Q1Ds", "X1Ds"), "O2s": ("OQs", "OXs"),
            "CO2s": ("COQs", "COXs"), "O3s": ("OOQs", "OOXs"), "O2t": ("OQt", "OXt"),
            "CO2t": ("COQt", "COXt")}
    out = {}
    for sp, (q, x) in rare.items():
        r18 = v[q] / v[sp] / nO[sp]
        r17 = v[x] / v[sp] / nO[sp]
        d18 = 1000 * np.log(r18 / R18_VSMOW)
        d17 = 1000 * np.log(r17 / R17_VSMOW)
        out[f"d18_{sp}"] = d18
        out[f"d17_{sp}"] = d17
        out[f"D17_{sp}"] = d17 - p.theta_equil * d18
    air_t = p.air_s * 10
    out["xO2"] = (v["O2t"] + v["OXt"] + v["OQt"]) / air_t
    out["xCO2t"] = (v["CO2t"] + v["COXt"] + v["COQt"]) / air_t
    out["xCO2s"] = (v["CO2s"] + v["COXs"] + v["COQs"]) / p.air_s
    out["xO3s"] = (v["O3s"] + v["OOXs"] + v["OOQs"]) / p.air_s
    out["xJ"] = out["xCO2s"] * out["D17_CO2s"] * p.air_s / (1 / p.k41)
    return {k: float(val) for k, val in out.items()}


def run(p: Params, t_end=1e6) -> dict:
    """Integrate to t_end and return the diagnostics at the end."""
    y = Model(p).integrate(t_end)[-1]
    return diagnostics(y, p)

