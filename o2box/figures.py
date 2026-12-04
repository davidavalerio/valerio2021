"""Regenerate the thesis figures from the rebuilt model, and draw the update.

Usage: uv run python -m o2box.figures   (writes outputs/*.png)
"""
from __future__ import annotations

import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from . import thesis

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs"
RU, HU = "#257de0", "#f47230"          # categorical slots 1 and 2 (validated pair)
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
AIR = {"RU": -0.441, "HU": -0.507}
NAME = {"RU": "Rice University", "HU": "Hebrew University"}
COL = {"RU": RU, "HU": HU}

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
    "legend.frameon": False, "savefig.dpi": 200, "savefig.bbox": "tight",
})
D17 = r"$\Delta'^{17}$O of Tropospheric O$_2$ (‰)"


def air_lines(ax, frames=("RU", "HU"), side="right"):
    x, dx, ha = (1.0, -4, "right") if side == "right" else (0.0, 4, "left")
    for fr in frames:
        ax.axhline(AIR[fr], color=COL[fr], ls="--", lw=1.2)
        ax.annotate(f"{NAME[fr]} Air", (x, AIR[fr]), xycoords=("axes fraction", "data"),
                    xytext=(dx, -10), textcoords="offset points", ha=ha, color=INK2, fontsize=8)


def fig6():
    d = thesis.figure6()
    fig, ax = plt.subplots(figsize=(5, 4.2))
    for fr in ("RU", "HU"):
        ax.plot(d[fr]["ft"], d[fr]["D17"], color=COL[fr], label=f"{NAME[fr]} Run")
    air_lines(ax, side="right")
    ax.set(xlabel="Terrestrial Fraction of Global GOP", ylabel=D17, ylim=(-0.60, -0.25), xlim=(0, 1))
    ax.legend(loc="upper left")
    ax.set_title("Figure 6, Regenerated", loc="left", fontsize=11)
    fig.savefig(OUT / "fig6.png")
    plt.close(fig)


def fig7():
    d = thesis.figure7()
    fig, ax = plt.subplots(figsize=(5, 4.2))
    ax.plot(d["theta"], d["D17"], color=INK, label="Model (Leaf Water 4.4‰)")
    for name, th in [("MRt", 0.525), ("Dark Resp.", 0.520), ("COX", 0.516), ("AOX", 0.514),
                     ("PR", 0.509), ("MRm", 0.496)]:
        y = np.interp(th, d["theta"], d["D17"])
        ax.plot(th, y, "o", ms=6, color=RU if name == "Dark Resp." else HU,
                mec="white", mew=1.5, zorder=3)
        ax.annotate(f"{name} {th:.3f}", (th, y), xytext=(-8, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=8, color=INK2)
    air_lines(ax)
    ax.set(xlabel=r"Global $\theta_{O_2\ uptake}$", ylabel=D17, xlim=(0.47, 0.55), ylim=(-0.9, -0.1))
    ax.set_title("Figure 7, Regenerated", loc="left", fontsize=11)
    fig.savefig(OUT / "fig7.png")
    plt.close(fig)


def fig8():
    d = thesis.figure8()
    fig, ax = plt.subplots(figsize=(5, 4.2))
    for fr in ("RU", "HU"):
        ax.plot(d[fr]["fCOX"], d[fr]["D17"], color=COL[fr], label=f"{NAME[fr]} Run (Table 4 Thetas)")
    air_lines(ax, side="right")
    ax.set(xlabel="COX Fraction (Rest Photorespiration)", ylabel=D17, ylim=(-0.60, -0.25), xlim=(0, 1))
    ax.legend(loc="upper left")
    ax.set_title("Figure 8, Regenerated From Table 4", loc="left", fontsize=11)
    fig.savefig(OUT / "fig8.png")
    plt.close(fig)


def fig9():
    d = thesis.figure9()
    digi = json.loads((ROOT / "reference" / "digitized.json").read_text())["fig9"]
    fig, ax = plt.subplots(figsize=(5, 4.6))
    for fr, mk in (("RU", "^"), ("HU", "o")):
        ax.plot(d[fr]["theta"], d[fr]["D17"], mk, ms=8, color=COL[fr], mec="white", mew=1.5,
                label=f"{NAME[fr]} (Rebuilt)", zorder=3)
        ax.plot([p["theta"] for p in digi[fr]], [p["D17"] for p in digi[fr]], mk, ms=11,
                mfc="none", mec=INK2, mew=1, label=f"{NAME[fr]} (As Printed)", zorder=2)
        off, ha = ((8, -3), "left") if fr == "RU" else ((-10, -3), "right")
        for f, x, y in zip(d[fr]["f_mrm"], d[fr]["theta"], d[fr]["D17"]):
            ax.annotate(f"{int(round(f*100))}%", (x, y), xytext=off, textcoords="offset points",
                        fontsize=7, color=INK2, ha=ha)
    air_lines(ax)
    ax.set(xlabel=r"Global $\theta_{O_2\ uptake}$", ylabel=D17, xlim=(0.510, 0.520), ylim=(-0.54, -0.34))
    ax.legend(loc="upper left", fontsize=8)
    ax.set_title("Figure 9, Rebuilt Over the Printed Points", loc="left", fontsize=11)
    fig.savefig(OUT / "fig9.png")
    plt.close(fig)


def fig10():
    # Values as entered in the 2021 script, from the papers it cites there
    # (not rechecked against those papers here).
    pts = {"BATS": (np.mean([8.6, 7.6, 9.9]), np.mean([37.1, 47.5, 76.2])),
           "CalCOFI": (529 / 12, 235), "CEP": (184 / 3.1, 184), "WEP": (121 / 8.2, 121),
           "HOT": (42, 103), "SO": (np.mean([39.1, 27]), np.mean([144, 159]))}
    fig, ax = plt.subplots(figsize=(5, 4.6))
    x = np.linspace(0, 100, 2)
    for slope, lab, ls in ((3.3, "3.3, Halsey et al. 2010", "-"),
                           (3.3 * 1.45, "4.8, Thesis (Adds 45% of Base GOP)", "--"),
                           (3.3 / 0.55, "6.0, If 45% of Total GOP (Figure 9's Definition)", ":")):
        ax.plot(x, slope * x, color=HU, ls=ls, lw=1.6, label=lab)
    for name, (c, g) in pts.items():
        ax.plot(c, g, "o", ms=7, color=INK, mec="white", mew=1.5, zorder=3)
        ax.annotate(name, (c, g), xytext=(6, 4), textcoords="offset points", fontsize=8, color=INK2)
    ax.set(xlabel=r"Mixed-Layer $^{14}$C Net Production (mmol C m$^{-2}$ d$^{-1}$)",
           ylabel=r"$\Delta'^{17}$O Gross O$_2$ Production (mmol m$^{-2}$ d$^{-1}$)",
           xlim=(0, 100), ylim=(0, 500))
    ax.legend(loc="upper left", fontsize=8)
    ax.set_title("Figure 10, Redrawn", loc="left", fontsize=11)
    fig.savefig(OUT / "fig10.png")
    plt.close(fig)


def steps():
    d = json.loads((OUT / "steps.json").read_text())
    f = np.array(d["f"])
    keep = [("printed", "-", "Thesis (Figure 9's Inputs)"), ("chem_flux", "--", "Budget as Stated, Chemistry Corrected"),
            ("bio_flux_literal", ":", "Plus Pathway-Specific Isotope Effects")]
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.2), sharey=True)
    for ax, fr in zip(axes, ("RU", "HU")):
        for sid, ls, lab in keep:
            s = next(s for s in d["steps"] if s["id"] == sid)
            ax.plot(f * 100, s[fr], color=COL[fr], ls=ls, label=lab)
        ax.axhline(AIR[fr], color=INK2, lw=1.2)
        ax.annotate("Air", (95, AIR[fr]), xytext=(-4, 4), textcoords="offset points",
                    ha="right", fontsize=8, color=INK2)
        ax.set(xlabel="Mehler-Like Uptake, % of Marine Gross O$_2$ Production", xlim=(0, 95),
               ylim=(-0.8, -0.3))
        ax.set_title(f"{NAME[fr]} Frame", loc="left", fontsize=11)
        ax.legend(loc="lower left", fontsize=8)
    axes[0].set_ylabel(D17)
    fig.savefig(OUT / "update_steps.png")
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    for fn in (fig6, fig7, fig8, fig9, fig10):
        fn()
    if (OUT / "steps.json").exists():
        steps()


if __name__ == "__main__":
    main()
