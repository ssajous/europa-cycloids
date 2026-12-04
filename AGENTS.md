# AGENTS.md

This file provides guidance to AI coding agents (Claude Code, Codex, etc.) when working with code in this repository.

## What this is

Research code for fitting tidal-stress models to cycloidal fractures on Europa. Observed cycloid traces are matched against diurnal (and optionally NSR) tidal stress fields; an optimizer searches spin-pole phase, obliquity, and longitude offset for the best fit. Work happens in Jupyter notebooks under `src/` that drive a handful of flat Python modules.

## Environment (uv)

Dependencies are managed with [uv](https://docs.astral.sh/uv/). `pyproject.toml` is the only dependency spec, and `uv.lock` is committed. The project is a uv *virtual* project (`package = false`): the code in `src/` is not installable, and the notebooks import it directly. Python is pinned to 3.10 (`.python-version` = 3.10.10, `requires-python = ">=3.10,<3.11"`).

```bash
uv sync
```

```bash
cd src && uv run jupyter lab
```

Run a module or one-off script with `uv run python ...` from inside `src/` (see below). Add a dependency with `uv add <pkg>`, and add notebook or dev-only tooling with `uv add --dev <pkg>` (the `dev` group holds `jupyterlab` and `ipykernel`). Commit `uv.lock` whenever it changes.

**NumPy is pinned to `>=1.24,<1.25` on purpose.** `_MEWtools.lovefunc` uses `np.lib.pad` and compares an ndarray against `[]`. Both fail on NumPy ≥ 1.25, which breaks `utils.import_structure()`. The SIMON fitting path itself doesn't need the pin. Fix `_MEWtools` before relaxing it.

Theano isn't installed, because it doesn't support Python 3.10. `StressTools` still imports `sympy.printing.theanocode` cleanly, but `build_mew_stress_field` and `Sympy Theano.ipynb` won't run.

### Docker

The Docker image (`ghcr.io/astral-sh/uv` base) runs `uv sync --locked` into `/opt/venv` and serves Jupyter Lab:

```bash
docker-compose build
```

```bash
docker-compose up -d
```

Open `http://localhost:8899` (password `rhinos`). `src/` is mounted at `/app/src`, which is both the working directory and `PYTHONPATH`. Stop with `docker-compose down`. Rebuild the image after any change to `pyproject.toml` or `uv.lock`.

### No tests or lint

There is no test suite, linter, or build step. `src/test_worker.py` is a multiprocessing demo used by `Sample.ipynb`, not a test. The only compiled code is the legacy C++ SIMON program: `make` in `src/legacy/SIMON` builds the `ec` binary (reference only; nothing in Python calls it).

## Working-directory assumptions

- Modules use flat imports (`import utils`, `import fitting`, `import curves.fitCurves`), so `src/` must be on `sys.path`.
- Data, cache, and output paths are **relative to the current working directory**: `./obsData/...` in `cycloidData.py`, `./cache` (joblib) in `StressTools.py`/`cycloidData.py`, `./output/<subdir>/` in notebooks and `fitting.match_stresses`. Run everything with cwd = `src/`. Output subfolders are not auto-created; `src/output/` and `cache/` are gitignored.
- Exception: `utils.import_interior` / `import_structure` resolve `interiors/` and `structures/` relative to `utils.py` itself.

## Architecture

### Two independent stress backends

1. **SIMON** (used by all fitting): `StressEquations.py` is a numba port of `legacy/SIMON/StressCalcModuleVisco.C` (closed-form viscoelastic diurnal + NSR stress). It is configured by `src/interiors/*.yml` (precomputed Love numbers and modal strengths), loaded through `utils.import_interior()` into a `utils.Interior`. `getStress(...)` returns `(max principal stress, heading in radians, ...)` for one point and one time step.
2. **MEW** (exploratory/comparison): `_MEWtools.py` builds a `satellite` symbolically with sympy from a layered body in `src/structures/*.yml` (radii, density, rigidity, viscosity per layer) and computes Love numbers itself. It is loaded with `utils.import_structure()`. `StressTools.build_stress_field` / `build_mew_stress_field` lambdify or theano-compile its expressions. It is used in `Compare SIMON and MEWTools.ipynb`, `Sympy Theano.ipynb`, and `TIDALpackage.ipynb`.

`StressEquationsCUDA.py` is an unused GPU experiment. `thermalStress/` is a separate 1-D ice-shell thermal-stress solver used only by `Thermal Stress.ipynb`.

### Fitting pipeline (SIMON)

`obsData/*.txt` (lon/lat traces) → `cycloidData.load_<name>()` (each cycloid is hand-sliced into overlapping arcs at cusps, with a per-cycloid Bézier `max_error`) → `fitting.create_cycloid_bezier` (resamples each arc to N evenly spaced points with `pointNumber`, `arcNumber`, `heading`, `isCusp`) → `StressTools.build_simon_stress_field` (joblib-parallel over points, 360 time steps per orbit) → `fitting.find_heading_error` (match observed heading to stress heading per point) + `calc_monotonic_errors` → loss → `fitting.Adam.minimize`.

- `cycloidData.load_all_cycloids()` returns a dict of `Cycloid(points, curve, arcs)` namedtuples keyed by name.
- `fitting.test_stress_parameters` is the objective passed to `Adam.minimize`. Its gradient is a central finite difference of the loss on the same batch (step `fitting.GRADIENT_STEP`, in normalized units), costing two extra stress-field evaluations per parameter. `Adam.minimize` still passes `param_diff` and `previous_error`, but the objective ignores them.
- The loss is a true RMS (`sqrt(mean(e²))`) of the weighted heading error in degrees, so batch, full-curve, and cross-cycloid losses are comparable. Heading differences are taken modulo 180° (fracture orientations).
- Batch losses are noisy (16 points by default), so never rank fits by them directly. Use `Adam.minimize(..., full_loss_function=fitting.calc_full_curve_loss)` for the best case and `fitting.rank_fits_on_full_curve` for top-N selection; both re-score candidates on the whole curve.
- `Adam(decay=...)` shrinks the step as `alpha / sqrt(1 + decay * t)`; the notebook uses `alpha=0.05, decay=0.05`. `minimize` stops early when the windowed average loss stops improving (`patience`, `loss_window`, `min_improvement`); the `threshold` argument is rarely reached.
- The higher-level drivers (`process_cycloid_by_name`, `direct_fit`, `process_cycloid_top_fits`, `getConstraints`) are defined **inside notebook cells** in `Cycloid Fitting Redux.ipynb` (current) and `Cycloid Fitting.ipynb` (older, large), not in any module.

## Gotchas

- **Stale cache:** `get_simon_stress_field`, `get_stress_field`, and `get_mew_stress_field` are `joblib.Memory` wrappers keyed on arguments. Editing `StressEquations.py` does not invalidate `src/cache`; delete it after changing the stress math. `test_stress_parameters` calls the uncached `build_simon_stress_field`, while `match_stresses` uses the cached version for the main field.
- **Coordinates and units:** longitudes in point frames are degrees **west**. `get_stresses_for_point` passes colatitude `radians(90 - lat)` and `radians(360 - lon)` to `getStress`. Phase is in degrees. Obliquity is in degrees in the optimizer parameters but radians at the `StressTools` boundary. The Odessa and Mira loaders shift longitude by 180° via `convert_lon` (their source files are `*P180.txt`).
- **Normalized parameters:** the optimizer works on parameters in [0, 1]. They are denormalized with `min_vals = [0, 0.1, 0]` / `max_vals = [360, 1, 360]` (phase, obliquity, longitude), which is duplicated in `calc_stress_parameter_errors` and the notebook. A 2-element parameter vector means longitude is fixed at 0. Constraint dicts passed to `Adam.minimize` are also in normalized units; the notebook's `getConstraints` and `get_longitude_only_constraints` take degrees and convert, but `tight_obliquity_contstraints` is written directly in normalized units.
- **Hard-coded values:** the orbital period is 306000 s in `StressEquations.py` (the interior yml's `period_duration_seconds` is not read), eccentricity is 0.01 and NSR is 0 in the fitting objective, and `calculate_loss` assumes 100 points per curve.
- **Stale notebooks:** `Sample.ipynb` and `Performance Testing.ipynb` import `curves.fitArcs`, which no longer exists.
- `StressTools` imports `sympy.printing.theanocode` at module load, so a SymPy upgrade that drops that module would break every fitting import (the locked 1.14 still ships it).
