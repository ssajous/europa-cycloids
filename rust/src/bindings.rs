//! PyO3 bindings: the `cycloid_core` Python module.

use pyo3::prelude::*;

/// Returns "release" or "debug" so callers can confirm they are not benchmarking an unoptimised build.
#[pyfunction]
fn build_profile() -> &'static str {
    if cfg!(debug_assertions) {
        "debug"
    } else {
        "release"
    }
}

#[pymodule]
fn cycloid_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(build_profile, m)?)?;
    Ok(())
}
