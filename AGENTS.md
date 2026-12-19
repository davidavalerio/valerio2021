# valerio2021

Reproduction and update of the box model in David Valerio's 2021 Rice M.S. thesis, "Large contribution of light-dependent oxygen uptake to global O2 cycling" (hdl 1911/111345). Cairn task PERS-542.

## Layout

- `o2box/` is the model. `model.py` holds the reaction network, carried over term for term from the near-final 2021 script, with every input in `Params`; `budget.py` the O2 flux budget behind Figure 9; `thesis.py` the thesis runs with the inputs that reproduce what was printed; `update.py` the corrected chemistry and biosphere; `steps.py` the change-by-change comparison; `uncertainty.py` the uncertainty sweep; `figures.py` the figures.
- `reference/` holds what the rebuild must hit: `thesis.json` (every printed number, its tolerance, and whether it is expected to match or is a recorded conflict), `digitized.json` (points read off the thesis figures by `tools/digitize.py`) and the original figure images.
- `legacy/` is the 2019–2021 code as it was left, untouched. `tools/run_legacy.py` runs a legacy script unchanged except for how much it writes, in its own environment (`tools/legacy-requirements.txt`); `legacy-outputs/` keeps those runs.
- `young2014/` holds `compare.py`, which copies the Young et al. (2014) Fortran from the thesis files in Drive (it is not redistributed here), removes one stray line so a current compiler runs it, and runs it beside the legacy Python port, with the derivative check and its saved results.
- `outputs/` is generated: figures and JSON from `o2box.figures`, `o2box.steps` and `o2box.uncertainty`.

## Running

`uv sync`, then `uv run pytest` (reproduction tests, about 30 s), `uv run python -m o2box.steps`, `uv run python -m o2box.uncertainty 200 updated` or `thesis` (about 45 min each on the mini) and `uv run python -m o2box.figures`. The Fortran comparison needs gfortran (Homebrew `gcc`) and runs in the legacy environment, as its docstring shows.

## Rules

- A change to the model keeps `uv run pytest` passing; a printed thesis value that starts or stops matching is updated in `reference/thesis.json` with its note, never by loosening a tolerance silently.
- `legacy/` and `reference/thesis-figures/` are records: never edited.
- The results pages live in the personal Drive at `5-Education/3-Rice/3-Research/Model Revival/`, which has its own AGENTS.md.
