# valerio2021

Code for the box model in [Valerio 2021, "Large contribution of light-dependent oxygen uptake to global O₂ cycling"](https://hdl.handle.net/1911/111345) (M.S. thesis, Rice University; advisor Laurence Yeung), rebuilt from the near-final scripts so that it reproduces the thesis, then corrected and rerun with the literature since 2021.

The model is a four-box chemical reaction network (stratosphere, troposphere, terrestrial and marine biosphere/hydrosphere) for the oxygen triple-isotope composition (Δ′¹⁷O) of tropospheric O₂, modified from [Young et al. (2014)](https://www.sciencedirect.com/science/article/abs/pii/S0016703714001914). The thesis argued that marine flavodiiron ("Mehler-like") O₂ uptake equal to 40–50 % of marine gross O₂ production brings the model into agreement with air measured in two laboratory reference frames.

## Reproduction

The thesis's final scripts were never pushed. The near-final scripts (in `legacy/`, untouched) turn out to be the final model with two inputs changed: leaf-water enrichment of 4.4 ‰ (as the thesis text states) instead of 5 ‰, and a global uptake θ of 0.5189. With those, the rebuilt model (`o2box/`) reproduces Table 3, Figure 7 (to 0.0003 ‰ at every marked point) and Figure 9 (all twelve points, to 0.0003 ‰ at the printed θ). Some numbers in the Results text come from the near-final 5 ‰ calibration instead. Figure 9's θ values follow from the flux budget only if marine production is ¹⁴C production × 1.07 rather than ¹⁴C production ÷ 0.37 as the text says. `reference/thesis.json` lists every printed number, how it was matched, and the conflicts that no single set of inputs resolves (the printed δ′¹⁷O of tropospheric O₂, three of Figure 8's end points, a constant 0.00024 θ offset in Figure 9's Hebrew points, and Figure 9's printed points, which meet Hebrew air at 45 % and do not reach Rice air by 50 %, where the rebuilt model puts the Rice crossing at 52 %).

The rebuilt model gives the near-final script's output to 10⁻⁸ ‰. Its stratospheric equations give the same derivatives as Young et al.'s Fortran to 2 × 10⁻⁹ (relative), and the repo's earlier Python port of that Fortran, once one transcription error is fixed (K9 entered as 1000 for 10,000 per year), matches a 20,000-year Fortran run to 0.00005 ‰ (`young2014/compare.py`; the Fortran itself is not redistributed here).

## Corrections

Two isotope-bookkeeping errors entered in 2021, both absent from Young et al.'s original. The thesis changed CO₂ + O(¹D) branching to ⅓ : ⅔, which assumes CO₂ has two exchangeable oxygen atoms, but kept Young's one-oxygen bookkeeping for CO₂; and it ran OOQ + O(¹D) → O₂ + OQ at half the rate of O₃ + O(¹D) → 2 O₂. With every fractionation switched off, the 2021 chemistry still makes +1.4 ‰ Δ′¹⁷O in stratospheric CO₂ and −0.1 ‰ in tropospheric O₂; corrected, every value is within 0.01 ‰ of zero (`tests/`). Retuned the thesis's own way, the corrected chemistry gives tropospheric O₂ about 0.12 ‰ more negative when tuned to the Δ′¹⁷O of stratospheric CO₂, and close to the 2021 value when tuned to the stratosphere-to-troposphere Δ′¹⁷O flux, Table 3's other target.

The corrected biosphere gives each uptake pathway its own ¹⁸ε as well as its own θ (the 2021 model applied each box's bulk ¹⁸ε, about 24 ‰ in the ocean, to the Mehler-like term, measured at 9.6 ‰), and lets the land share and the size of global production follow the flux budget. See `o2box/update.py`, `o2box/steps.py` and the results below.

## Results

Where each laboratory frame's model meets its own air value, as a share of marine gross O₂ production taken by Mehler-like uptake (`outputs/steps.json`, `outputs/uncertainty-*.json`):

| Version | Rice Frame | Hebrew Frame |
|---|---:|---:|
| Figure 9's printed points | not reached by 50 % | 45 % |
| Rebuilt with Figure 9's inputs | 52 % | 48 % |
| Marine production as the text states | 37 % | 35 % |
| Chemistry corrected, tuned to the stratospheric Δ′¹⁷O flux | 34 % | 30 % |
| Biosphere corrected, dark-respiration ¹⁸ε from the literature | 79 % | 89 % |
| Biosphere corrected, bulk ¹⁸ε held to the thesis's values | not reached; no calibration past about 70 % | same |

Over 200 draws of every uncertain input, with inputs updated from the literature since 2021 (Ar-free respiration θ 0.5196, Ar-free air −0.432 ± 0.010 ‰, Hebrew air between −0.453 and −0.507 ‰, DOC photo-oxidation up to 3 % of marine uptake), the 5th–50th–95th percentiles are 22–34–48 % (Rice) and 9–24–42 % (Hebrew) in the 2021 formulation, and 50–77–89 % and 49–84–92 % in the corrected one, where meeting air also needs leaf water enriched 26 ‰ and 40 ‰ at the median (the thesis used 4.4 ‰). Holding each box's bulk ¹⁸ε, air is not reached in 199 of 200 Rice draws and 95 % of Hebrew draws. Flavodiiron-bearing phytoplankton, at the highest flux fractions measured in culture, could supply roughly 6–27 %. With the measured ¹⁸ε of Mehler-like uptake (9.6 ‰) and its O₂ counted in gross production, the term cannot close the budget; the 0.07–0.09 ‰ gap between model and Ar-free air that the thesis identified remains.

## Running

```
uv sync
uv run pytest                              # reproduction tests, about 30 s
uv run python -m o2box.steps               # change-by-change comparison
uv run python -m o2box.uncertainty 200 updated   # uncertainty sweep, about 45 min on 8 cores
uv run python -m o2box.figures
```

The legacy scripts need the pandas 1.x of their era and run in their own environment (`tools/run_legacy.py` has the command).

## Credits

Model and thesis by David A. Valerio. The 2026 rebuild, tests and update were written by Claude Opus 5.5 (Anthropic) under his direction; the plan was reviewed by Claude Fable 5.2, GPT 6.2 Astra and Gemini Carbon, and the literature review was run by Claude Opus 5.5 and GPT 6.2 Sol.
