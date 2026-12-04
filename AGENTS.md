# AGENTS.md

This file provides guidance to AI coding agents (Claude Code, Codex, etc.) when working with code in this repository.

## What this is

Research code for fitting tidal-stress models to cycloidal fractures on Europa. Observed cycloid traces are matched against diurnal (and optionally NSR) tidal stress fields; an optimizer searches spin-pole phase, obliquity, and longitude offset for the best fit. Work happens in Jupyter notebooks under `src/` that drive a handful of flat Python modules. The numerical core of the fitting path runs in a Rust extension (`cycloid_core`, built from `rust/`); the Python modules wrap it and keep the original Python implementations as a reference.

## Environment (uv)

Dependencies are managed with [uv](https://docs.astral.sh/uv/). `pyproject.toml` is the only dependency spec, and `uv.lock` is committed. The project is a uv *virtual* project (`package = false`): the code in `src/` is not installable, and the notebooks import it directly. Python is pinned to 3.10 (`.python-version` = 3.10.10, `requires-python = ">=3.10,<3.11"`).

```bash
uv sync
```

`uv sync` also compiles the Rust extension, so a stable Rust toolchain (`cargo`, `rustc`, version 1.85 or newer; `rust-version` in `rust/Cargo.toml`) must be installed. `cycloid-core` is a uv path dependency (`[tool.uv.sources] cycloid-core = { path = "rust" }`) built with maturin in release mode. `rust/pyproject.toml` sets `tool.uv.cache-keys` to the crate's sources, so editing any `rust/src/**/*.rs`, `Cargo.toml` or `Cargo.lock` makes the next `uv sync` or `uv run ...` rebuild it; a running notebook kernel must be restarted to load the new build.

```bash
cd src && uv run jupyter lab
```

Run a module or one-off script with `uv run python ...` from inside `src/` (see below). Add a dependency with `uv add <pkg>`, and add notebook or dev-only tooling with `uv add --dev <pkg>` (the `dev` group holds `jupyterlab` and `ipykernel`). Commit `uv.lock` whenever it changes.

**NumPy is pinned to `>=1.24,<1.25` on purpose.** `_MEWtools.lovefunc` uses `np.lib.pad` and compares an ndarray against `[]`. Both fail on NumPy ≥ 1.25, which breaks `utils.import_structure()`. The SIMON fitting path itself doesn't need the pin. Fix `_MEWtools` before relaxing it.

Theano isn't installed, because it doesn't support Python 3.10. `StressTools` still imports `sympy.printing.theanocode` cleanly, but `build_mew_stress_field` and `Sympy Theano.ipynb` won't run.

### Docker

The Docker image (`ghcr.io/astral-sh/uv` base, with the Rust toolchain copied in from the official `rust` image) runs `uv sync --locked` into `/opt/venv` and serves Jupyter Lab. The Python packages are installed in one layer and the extension is compiled in the next, so an edit under `rust/` does not reinstall the packages:

```bash
docker-compose build
```

```bash
docker-compose up -d
```

Open `http://localhost:8899` (password `rhinos`). `src/` is mounted at `/app/src`, which is both the working directory and `PYTHONPATH`. Stop with `docker-compose down`. Rebuild the image after any change to `pyproject.toml`, `uv.lock` or `rust/`.

The toolchain stays in the image (about 1.8 GB in all) because uv treats the extension like any other package: `uv sync`, `uv run` and `uv add` inside a container work, and recompile the extension if uv finds it out of date. A two-stage image without the toolchain was tried and dropped: uv compares file change times, so it always saw the copied sources as newer than the installed extension and tried to rebuild it.

### Tests, lint and benchmark

```bash
uv run pytest
```

```bash
cd rust && cargo test --no-default-features
```

```bash
cd rust && cargo clippy --all-targets
```

- `tests/` (pytest) compares the Rust backend against the Python reference on fixed inputs: stress field, Bézier curves for all ten cycloids, loss, per-point errors and gradient, `match_stresses` frames and the saved stress-field file, the Adam loop and fit ranking, and NaN or infinite inputs (`test_nonfinite.py`). `test_interrupt.py` interrupts a Rust fit in a child process. `tests/conftest.py` puts `src/` on `sys.path`, makes it the working directory, and restores the backend after each test. The suite takes about seven minutes, almost all of it in the Python reference.
- `cargo test --no-default-features` runs the Rust unit tests. The PyO3 bindings sit behind the `python` feature (on by default), so this needs no libpython.
- `uv run python benchmarks/bench_fitting.py` times both backends (`--backends rust` for Rust only, `--profile` for a cProfile of one notebook-style fit).
- There is no Python linter. `src/test_worker.py` is a multiprocessing demo used by `Sample.ipynb`, not a test.
- The legacy C++ SIMON program is still built separately: `make` in `src/legacy/SIMON` builds the `ec` binary (reference only; nothing calls it).

## Working-directory assumptions

- Modules use flat imports (`import utils`, `import fitting`, `import curves.fitCurves`), so `src/` must be on `sys.path`.
- Data, cache, and output paths are **relative to the current working directory**: `./obsData/...` in `cycloidData.py`, `./cache` (joblib) in `StressTools.py`/`cycloidData.py`, `./output/<subdir>/` in notebooks and `fitting.match_stresses`. Run everything with cwd = `src/`. `Cycloid Fitting Redux.ipynb` creates the output subfolders it writes to; `fitting.match_stresses(save_stress_field=True, path=...)` and the older `Cycloid Fitting.ipynb` do not, so the folder must exist. `src/output/` and `cache/` are gitignored.
- Exception: `utils.import_interior` / `import_structure` resolve `interiors/` and `structures/` relative to `utils.py` itself.

## Architecture

### Rust core and the backend switch

`rust/` is the crate `cycloid_core`:

- `stress.rs`: `Interior`, a line-by-line port of `StressEquations.getStress` (`get_stress`), and the fast path used everywhere else. Each stress component at a point is a single sinusoid in time, so `FieldContext::harmonics` computes its cosine and sine coefficients once per point and the 360 steps come from a shared `TimeTable`. `stress_field` builds the full field; NSR ≠ 0 falls back to the scalar equations.
- `matching.rs`: per-point best time step, the stress and time monotonicity coefficients, loss, central-difference gradient (`Evaluator`). `match_point` picks the step from cos 2δ without an `atan` per step and recomputes the reported values with the Python formulas; `match_point_reference` is the plain scan it falls back to when σθθ = σφφ.
- `optimizer.rs`: the Adam loop (`descend`, generic over the objective), `minimize` (batches, full-curve rescoring) and `rank_fits`. `rng.rs` is the seedable generator used for batches and `unstick` redraws.
- `metrics.rs` (`add_metrics`), `bezier.rs` (Schneider fitting and resampling), `fieldfile.rs` (writes the stress-field CSV as parallel gzip members, under a temporary name in the same folder until the file is complete).
- `bindings.rs`: the PyO3 module. Functions take and return NumPy arrays and release the GIL. The two calls that can run for seconds (`adam_minimize`, and `match_stresses` when it writes the field file) check for a pending interrupt every 50 ms and end with `KeyboardInterrupt`; the pure modules take that check as a closure (`minimize_unless`, `write_stress_field_unless`), so they do not depend on PyO3. The other calls are not interruptible while they run.

On the Python side:

- `src/backend.py` holds the switch: `EUROPA_BACKEND=python|rust` (default `rust`), `backend.set_backend(name)`, `backend.use_rust()`, and the `backend.using(name)` context manager.
- `src/rust_backend.py` is the only module that imports `cycloid_core`. It converts DataFrames and `utils.Interior` to arrays and builds result DataFrames with the same columns and dtypes as the Python code.
- Each ported function in `fitting.py` and `StressTools.py` dispatches on `backend.use_rust()` and keeps its original body under a `_py` name: `build_simon_stress_field`, `create_cycloid_bezier`, `calc_stress_parameter_errors`, `test_stress_parameters`, `match_stresses`, `rank_fits_on_full_curve`, and `Adam.minimize` (`Adam._minimize_py`). When changing behaviour, change both and keep the parity tests passing.
- `Adam.minimize` runs wholly in Rust only when the objective is `fitting.test_stress_parameters` and `full_loss_function` is `None` or `fitting.calc_full_curve_loss`. Any other objective runs the Python loop (whose objective calls still go to Rust one at a time). On the Rust path progress lines are printed after the fit finishes.
- Not ported: the MEW/sympy backend, thermal stress, plotting, file loading, and the KMeans step in `find_best_parameters`.

### Two independent stress backends

1. **SIMON** (used by all fitting): `StressEquations.py` is a numba port of `legacy/SIMON/StressCalcModuleVisco.C` (closed-form viscoelastic diurnal + NSR stress). It is configured by `src/interiors/*.yml` (precomputed Love numbers and modal strengths), loaded through `utils.import_interior()` into a `utils.Interior`. `getStress(...)` returns `(max principal stress, heading in radians, ...)` for one point and one time step.
2. **MEW** (exploratory/comparison): `_MEWtools.py` builds a `satellite` symbolically with sympy from a layered body in `src/structures/*.yml` (radii, density, rigidity, viscosity per layer) and computes Love numbers itself. It is loaded with `utils.import_structure()`. `StressTools.build_stress_field` / `build_mew_stress_field` lambdify or theano-compile its expressions. It is used in `Compare SIMON and MEWTools.ipynb`, `Sympy Theano.ipynb`, and `TIDALpackage.ipynb`.

`StressEquationsCUDA.py` is an unused GPU experiment. `thermalStress/` is a separate 1-D ice-shell thermal-stress solver used only by `Thermal Stress.ipynb`.

### Fitting pipeline (SIMON)

`obsData/*.txt` (lon/lat traces) → `cycloidData.load_<name>()` (each cycloid is hand-sliced into overlapping arcs at cusps, with a per-cycloid Bézier `max_error`) → `fitting.create_cycloid_bezier` (resamples each arc to N evenly spaced points with `pointNumber`, `arcNumber`, `heading`, `isCusp`) → `StressTools.build_simon_stress_field` (joblib-parallel over points, 360 time steps per orbit) → `fitting.find_heading_error` (match observed heading to stress heading per point) + `calc_monotonic_errors` → loss → `fitting.Adam.minimize`.

- `cycloidData.load_all_cycloids()` returns a dict of `Cycloid(points, curve, arcs)` namedtuples keyed by name.
- `fitting.test_stress_parameters` is the objective passed to `Adam.minimize`. Its gradient is a central finite difference of the loss on the same batch (step `fitting.GRADIENT_STEP`, in normalized units), costing two extra stress-field evaluations per parameter. The Python loop still passes `param_diff` and `previous_error`, but the objective ignores them.
- `Adam.minimize(..., seed=...)` makes a fit repeatable (the two backends draw different batches from the same seed; without a seed both follow `np.random`). `batch_indices=` supplies the batch rows of every iteration and exists for comparing runs step by step.
- The loss is a true RMS (`sqrt(mean(e²))`) of the weighted heading error in degrees, so batch, full-curve, and cross-cycloid losses are comparable. Heading differences are taken modulo 180° (fracture orientations).
- Batch losses are noisy (16 points by default), so never rank fits by them directly. Use `Adam.minimize(..., full_loss_function=fitting.calc_full_curve_loss)` for the best case and `fitting.rank_fits_on_full_curve` for top-N selection; both re-score candidates on the whole curve.
- `Adam(decay=...)` shrinks the step as `alpha / sqrt(1 + decay * t)`; the notebook uses `alpha=0.05, decay=0.05`. `minimize` stops early when the windowed average loss stops improving (`patience`, `loss_window`, `min_improvement`); the `threshold` argument is rarely reached.
- The higher-level drivers (`process_cycloid_by_name`, `direct_fit`, `process_cycloid_top_fits`, `getConstraints`) are defined **inside notebook cells** in `Cycloid Fitting Redux.ipynb` (current) and `Cycloid Fitting.ipynb` (older, large), not in any module.

## Gotchas

- **Stale cache (Python backend):** `get_simon_stress_field`, `get_stress_field`, and `get_mew_stress_field` are `joblib.Memory` wrappers keyed on arguments. Editing `StressEquations.py` does not invalidate `src/cache`; delete it after changing the stress math. `test_stress_parameters_py` calls the uncached field builder, while `match_stresses_py` uses the cached version for the main field. On the Rust backend `get_simon_stress_field` skips the cache, because recomputing is faster than hashing the inputs.
- **Behaviours the Rust port keeps on purpose** (they match the Python code; do not "fix" one side only): `overallMaxStress` is the maximum over all 360 steps, taken before the positive-stress filter; points with no positive-stress step drop out of the loss, as do points (and cusps) whose observed heading is NaN or infinite, and a NaN loss ends the Adam loop; a NaN or infinite model parameter, or coordinate of a batch point or cusp, raises `ValueError` (in Python from rounding a NaN stress heading, in Rust from an explicit check), while such a coordinate in a row that is neither in the batch nor a cusp is ignored; the optimizer objective takes cusps from the unshifted dataset while `match_stresses` shifts cusps by the longitude parameter (this only matters for 3-parameter fits); `timeError` is computed per arc over the matched batch rows; the Bézier fitter compares squared distances with `max_error`, gates reparameterisation on `error**2`, and samples curves without reaching t = 1; `round_heading` rounds halves to even.
- **Where the backends can differ:** when no point of a batch has a positive-stress step, Rust returns a NaN loss and a zero gradient, while the Python reference raises a `ValueError` inside pandas (this needs every batch point to have no tensile stress at any step, or an observed heading that is NaN or infinite); duplicate (lon, lat) rows are counted k² times by Python's merge and once by Rust (no curve has duplicates); Rust-built frames have a fresh `RangeIndex` and `float64` lon/lat, where Python keeps the source index and integer lon/lat stay `int64`; when every cusp's observed heading is NaN or infinite Rust raises `ValueError` and Python raises `TypeError`; 1-parameter vectors raise in Rust; on an exact tie in heading difference and stress Python keeps several rows for a point and Rust keeps the earliest step (not seen in the data); sorts by loss are stable in Rust and unspecified for equal losses in NumPy; `rank_fits_on_full_curve` returns an empty array instead of raising when no history row is usable; the stress-field CSV written by Rust uses `1e-5` where pandas writes `1e-05` and is made of several concatenated gzip members (pandas, `gzip` and `zcat` read it as one file).
- **Comparing fits between backends:** two free-running fits can drift apart even with identical batches, because a fit amplifies last-bit differences (about 100x per iteration on some curves, such as the 3-parameter sidon fit in the tests). `tests/test_optimizer.py` therefore drives the Python loop along the Rust trajectory and checks every step (`replay_in_python`), including the threshold stop and `unstick` redraws; it also compares one free-running 60-iteration fit on alex, where the two backends stay together. Read stress-field files with `pd.read_csv(..., float_precision='round_trip')` when exact values matter; the default parser can be one unit in the last place off.
- **macOS:** `rust/Cargo.toml` sets `strip = "none"`. With Cargo's default release stripping the extension fails to load on recent macOS ("mis-aligned LINKEDIT string pool").
- **Coordinates and units:** longitudes in point frames are degrees **west**. `get_stresses_for_point` passes colatitude `radians(90 - lat)` and `radians(360 - lon)` to `getStress`. Phase is in degrees. Obliquity is in degrees in the optimizer parameters but radians at the `StressTools` boundary. The Odessa and Mira loaders shift longitude by 180° via `convert_lon` (their source files are `*P180.txt`).
- **Normalized parameters:** the optimizer works on parameters in [0, 1]. They are denormalized with `min_vals = [0, 0.1, 0]` / `max_vals = [360, 1, 360]` (phase, obliquity, longitude), which is duplicated in `calc_stress_parameter_errors_py`, the notebook, and `matching::MIN_VALUES` / `MAX_VALUES` in Rust. A 2-element parameter vector means longitude is fixed at 0. Constraint dicts passed to `Adam.minimize` are also in normalized units; the notebook's `getConstraints` and `get_longitude_only_constraints` take degrees and convert, but `tight_obliquity_contstraints` is written directly in normalized units.
- **Hard-coded values:** the orbital period is 306000 s in `StressEquations.py` (the interior yml's `period_duration_seconds` is not read), eccentricity is 0.01 and NSR is 0 in the fitting objective (in Rust: `stress::PERIOD_SECONDS`, `matching::ECCENTRICITY` and `matching::STEPS`), and `calculate_loss` assumes 100 points per curve.
- **Stale notebooks:** `Sample.ipynb` and `Performance Testing.ipynb` import `curves.fitArcs`, which no longer exists.
- `StressTools` imports `sympy.printing.theanocode` at module load, so a SymPy upgrade that drops that module would break every fitting import (the locked 1.14 still ships it).
