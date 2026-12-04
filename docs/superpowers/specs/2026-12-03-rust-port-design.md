# Rust port of the cycloid fitting core

Date: 2026-12-03. Status: approved in conversation (approach, fork location, Python reference); implemented. The
layout and module list below were updated to match what was built.

## Intent

`Cycloid Fitting Redux.ipynb` is slow because every optimizer iteration goes through pandas merges, group-bys and
joblib process dispatch. Measured on an M2 Max: one `test_stress_parameters` call is about 0.4 s with two parameters and
0.6 s with three, so a 2000-iteration fit is about 13 minutes per cycloid. The goal is to move the numerical core to
Rust for maximum performance while the analysis is still driven from the notebook through Python.

## Goals

- All mathematical processing under the Redux notebook runs in Rust: SIMON stress equations (diurnal and NSR), stress
  field generation, heading matching, monotonicity coefficients, loss, finite-difference gradient, the Adam loop,
  full-curve rescoring and ranking, fit metrics, and Bézier arc fitting.
- The notebook keeps working through `fitting`, `StressTools` and `cycloidData` with the same function names and the
  same DataFrame outputs.
- Results match the Python implementation on fixed inputs (same numerics: 360 time steps, `GRADIENT_STEP`, central
  differences, same loss).

## Non-goals

- Changing the science: no new loss, no new optimizer, no change to step counts. Algorithmic shortcuts that alter
  results are out of scope.
- Porting the MEW/sympy backend, the thermal stress code, plotting, file loading, or the KMeans best-parameter step
  (runs once per fit, stays on scikit-learn).
- Fixing known quirks. They are ported as they are and listed below.

## Decisions made by the user

- The port lives on a long-lived branch of this repository that is not merged into master.
- The existing Python implementations stay in place as a reference. Rust is the default backend and one switch flips
  back to pure Python.

## Approaches considered

1. **Rust kernels called per iteration** (stress field in Rust, loop and matching in Python). Smallest change, but the
   measurements show the cost is pandas/joblib overhead rather than the math, so most of the time would remain.
2. **Whole fit in Rust, one call per fit** (chosen). Numpy arrays cross the boundary once in each direction and
   DataFrames are built only at the edge. Removes the overhead entirely and lets the GIL be released.
3. **Standalone Rust CLI writing result files.** Fast, but the notebook would lose its in-memory workflow and every
   helper would need a file round trip.

## Design

### Layout

- `rust/`: a Cargo crate plus a maturin `pyproject.toml`, exposing the Python extension module `cycloid_core`.
  Dependencies: `pyo3`, `numpy`, `rayon`, `flate2` (gzip) and `ryu` (number formatting); random numbers come from a
  small generator in the crate. The root `pyproject.toml` depends on it as a uv path source so `uv sync` builds it in
  release mode.
- `src/rust_backend.py`: the only Python file that imports `cycloid_core`. It converts DataFrames and the `Interior`
  object to arrays and converts results back to DataFrames with the same columns and dtypes as the Python code.
- `src/fitting.py`, `src/StressTools.py`: each ported public function keeps its Python body as `_py` reference and
  dispatches on `backend.use_rust()`. The switch is `EUROPA_BACKEND=python|rust` (default `rust`) or
  `backend.set_backend(...)` at runtime.
- `tests/`: pytest parity tests comparing the two backends.

### Rust modules

- `stress`: `Interior`, a faithful scalar `get_stress` (line-for-line port of `StressEquations.getStress`), and a fast
  path that precomputes, per point, the cosine/sine coefficients of the three stress components (each component is a
  single-frequency sinusoid in time) and then evaluates the 360 steps from a shared trig table. A Rust test checks the
  fast path against the scalar one.
- `matching`: per-point best time step (minimum folded heading difference, ties broken by maximum stress), the stress
  and time monotonicity coefficients, the weighted error and the RMS loss.
- `optimizer`: central-difference gradient, the Adam loop with constraints, patience-based early stopping, full-curve
  rescoring of the best batch candidates, and `rank_fits`. Takes a seed, and optionally an explicit sequence of batch
  indices so a trajectory can be compared step for step with the Python `Adam`.
- `metrics`: arc distances, cumulative lengths, K stress, heading change rate and acceleration.
- `bezier`: Schneider curve fitting and the resampling done by `fit_arc` / `create_cycloid_bezier`.
- `fieldfile`: writes the stress-field CSV of `match_stresses(save_stress_field=True)` as gzip members compressed in
  parallel.
- `rng`: the seedable generator behind batch draws and `unstick` redraws.
- `bindings`: PyO3 bindings, behind the `python` feature so the rest can be tested without Python. Long calls
  release the GIL. Rayon parallelises across points for large fields and across candidates when rescoring; the
  16-point objective itself stays single-threaded.

### Behaviours ported verbatim

1. `overallMaxStress` is the maximum over all 360 steps, taken before the positive-stress filter.
2. Points with no positive-stress step drop out of the mean, as do points whose observed heading is NaN or
   infinite. If none remain the loss is NaN and the gradient is 0 (in Rust; the final review found that the Python
   reference raises inside pandas in that case). A NaN or infinite parameter, or coordinate of a batch point or
   cusp, raises `ValueError` on both backends.
3. Per point: minimum `deltaHeading`, then maximum stress. Python keeps several rows on an exact tie; Rust keeps the
   earliest step. Exact ties have not been observed in the data.
4. `calc_stress_parameter_errors` takes cusps from the unshifted dataset, while `match_stresses` shifts cusps by the
   longitude parameter. This only affects 3-parameter fits.
5. `timeError` is computed per arc over the matched batch rows; `stressError` uses the first and last cusp per arc.
6. Bézier fitter quirks: squared distance compared with `error`, the `error**2` reparameterisation gate, and sampling
   that never reaches t = 1.
7. `round_heading` uses round-half-to-even.

### Verification

- Parity tests (pytest) on fixed inputs: stress field for a fixed set of points, per-point error array, loss and
  gradient for 2 and 3 parameters, `match_stresses` frames, Bézier curves for all ten cycloids, `rank_fits`, and
  Adam trajectories with injected batch indices. The trajectories are compared step by step (the Python loop is
  driven along the Rust trajectory), because two free-running fits amplify rounding differences.
- Rust unit test: fast stress path against the scalar port.
- Benchmarks before and after for one objective call, one full fit, and one whole notebook section.

### After the port

Re-profile a full notebook section. `check_fit` writes a gzip CSV of points × 360 rows (3.2 M rows for the 9000-point
curves) and `get_simon_stress_field` hashes its inputs into a joblib cache; these are expected to dominate once the
math is fast. If they do, the Rust path skips the joblib cache and writes the stress-field CSV from Rust.

Outcome: they did dominate (about 9.6 s of a 10 s `process_cycloid` run on alex), so both were done. Measured on an
M2 Max: a 2000-iteration fit went from about 13.7 minutes to 0.33 s, the stress-field file of a 9000-point curve from
about 45 s to 0.55 s, and the notebook's six fitting sections run in about 30 s in total.

### Packaging

- Dockerfile gains the Rust toolchain; README and AGENTS.md are updated (build requirements, backend switch, tests).
- `pytest` joins the `dev` dependency group.
