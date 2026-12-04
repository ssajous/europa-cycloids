# Europa Cycloid Modeling

Fits tidal stress models to cycloidal fractures on Europa. The analysis is driven from Jupyter notebooks in `src/`;
the numerical core (SIMON stress equations, heading matching, loss and gradient, the Adam loop, fit ranking, fit
metrics and Bézier arc fitting) runs in a Rust extension, `cycloid_core`, built from `rust/`.

## Local Setup (uv)
* Install [uv](https://docs.astral.sh/uv/getting-started/installation/)
* Install a [Rust toolchain](https://rustup.rs/) (stable, 1.85 or newer). `uv sync` compiles the extension with it.
* Run `uv sync` from the repository root. The first run compiles the extension, which takes a minute or two.
* Run `cd src && uv run jupyter lab`

After editing anything under `rust/`, the next `uv sync` or `uv run ...` rebuilds the extension. Restart a running
notebook kernel to pick up the new build.

## Rust and Python backends

The notebooks call the same functions as before (`fitting`, `StressTools`, `cycloidData`). Each ported function runs
in Rust by default and keeps its original Python implementation as a reference under a `_py` name. To run the Python
implementations instead:

```bash
EUROPA_BACKEND=python uv run jupyter lab
```

or, inside a notebook:

```python
import backend
backend.set_backend('python')        # or 'rust'

with backend.using('python'):        # for a single block
    ...
```

The two backends give the same results on the same inputs; the tests compare them. Two things differ:

* `Adam.minimize` takes a `seed` for repeatable fits. The backends draw different batches from the same seed.
* On the Rust backend a fit prints its progress lines when it finishes rather than while it runs, and the whole fit
  runs in Rust only with `fitting.test_stress_parameters` as the objective (a custom objective uses the Python loop).

A fit running in Rust stops on Ctrl-C or on Interrupt in Jupyter, like the Python loop. NaN or infinite parameters and
coordinates raise a `ValueError` on both backends.

### Speed

Measured on an Apple M2 Max with `uv run python benchmarks/bench_fitting.py`:

| measurement                                             | python   | rust     |
|---------------------------------------------------------|----------|----------|
| objective call, 2 parameters                            | 400 ms   | 207 µs   |
| full-curve loss, sidon (900 points)                     | 1.56 s   | 398 µs   |
| 2000-iteration fit, alex, 2 parameters                  | 13.7 min | 307 ms   |
| 2000-iteration fit, alex, 3 parameters                  | 18.8 min | 525 ms   |
| rank 25 fits on the full curve, alex                    | 13.5 s   | 2 ms     |
| match_stresses + stress field file, sidon (9000 points) | 44.8 s   | 548 ms   |
| notebook `process_cycloid`, alex, 2000 iterations       | 14.0 min | 779 ms   |

The Python fit times are scaled up from 25 iterations. The Rust column varies from run to run, most of all the
`process_cycloid` row (0.75 to 0.87 s over eight runs).

## Tests

```bash
uv run pytest
```

```bash
cd rust && cargo test --no-default-features
```

`pytest` compares the Rust backend against the Python reference (it takes about seven minutes, almost all of it in the
Python reference). `cargo test --no-default-features` runs the Rust unit tests without needing Python.

## Docker Launch Instructions
* Install Docker
* Run `docker-compose build` (this also compiles the Rust extension inside the image)
* Run `docker-compose up -d`
* Launch web browser and navigate to `http://localhost:8899`

Notebook password is `rhinos`

The image includes the Rust toolchain, so `uv sync`, `uv run` and `uv add` also work inside a container. Changes made
there are lost with the container: to keep one, change `pyproject.toml` or `rust/` in the repository and rebuild the
image.


## Shutdown Server
* Run `docker-compose down`
