//! PyO3 bindings: the `cycloid_core` Python module.
//!
//! Functions take and return NumPy arrays; `src/rust_backend.py` turns those into the DataFrames the notebooks use.
//! Anything that can run for more than a few microseconds releases the GIL. The two calls that can run for seconds, a
//! fit and writing a stress field file, look for a pending interrupt as they go (see [`Interrupt`]).

use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::{Duration, Instant};

use pyo3::exceptions::{PyKeyboardInterrupt, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::bezier;
use crate::fieldfile::{self, FieldFileError};
use crate::matching::{self, Evaluator, FitError, ModelParams};
use crate::metrics;
use crate::optimizer::{self, Adam, Constraint, FitOptions, StopRules};
use crate::stress::{self, FieldParams, StressError};

fn stress_error(error: StressError) -> PyErr {
    PyValueError::new_err(error.to_string())
}

fn fit_error(error: FitError) -> PyErr {
    PyValueError::new_err(error.to_string())
}

/// Lets Ctrl-C, or Interrupt in Jupyter, stop a computation that runs without the GIL.
///
/// Python only records a signal when it arrives; the exception is raised when the interpreter is next asked to look.
/// [`Interrupt::pending`] asks, at most once every [`Interrupt::INTERVAL`], and keeps the exception a signal handler
/// raised (normally `KeyboardInterrupt`) so that the call can end with it. It has to be called from the thread that
/// made the call into this module: Python handles signals on its main thread only, and asking from another thread
/// does nothing.
struct Interrupt {
    state: Mutex<(Instant, Option<PyErr>)>,
}

impl Interrupt {
    const INTERVAL: Duration = Duration::from_millis(50);

    fn new() -> Self {
        Interrupt { state: Mutex::new((Instant::now(), None)) }
    }

    /// True once an interrupt has arrived.
    fn pending(&self) -> bool {
        let mut state = self.state.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
        if state.1.is_none() && state.0.elapsed() >= Self::INTERVAL {
            state.0 = Instant::now();
            state.1 = Python::attach(|py| py.check_signals()).err();
        }

        state.1.is_some()
    }

    /// The exception to end the call with.
    fn into_error(self) -> PyErr {
        let (_, error) = self.state.into_inner().unwrap_or_else(|poisoned| poisoned.into_inner());
        error.unwrap_or_else(|| PyKeyboardInterrupt::new_err(()))
    }
}

/// An error from matching a curve and, optionally, saving its stress field.
enum MatchError {
    Fit(FitError),
    File(FieldFileError),
}

impl From<FitError> for MatchError {
    fn from(error: FitError) -> Self {
        MatchError::Fit(error)
    }
}

impl MatchError {
    fn into_py(self, interrupt: Interrupt) -> PyErr {
        match self {
            MatchError::Fit(FitError::Interrupted) | MatchError::File(FieldFileError::Interrupted) => {
                interrupt.into_error()
            }
            MatchError::Fit(error) => fit_error(error),
            MatchError::File(FieldFileError::Stress(error)) => stress_error(error),
            // Becomes the matching OSError subclass, such as FileNotFoundError
            MatchError::File(FieldFileError::Io(error)) => error.into(),
        }
    }
}

/// Interior structure of the satellite, holding the values of `utils.Interior`.
#[pyclass(name = "Interior", module = "cycloid_core", frozen)]
#[derive(Clone)]
pub struct PyInterior {
    pub inner: stress::Interior,
}

#[pymethods]
impl PyInterior {
    #[new]
    #[pyo3(signature = (viscosity, rigidity, surface_gravity, radius, eccentricity, he, le, modal_strengths, hv, lv,
                        he_nsr=None, le_nsr=None, modal_strengths_nsr=Vec::new(), hv_nsr=Vec::new(),
                        lv_nsr=Vec::new()))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        viscosity: f64,
        rigidity: f64,
        surface_gravity: f64,
        radius: f64,
        eccentricity: f64,
        he: f64,
        le: f64,
        modal_strengths: Vec<f64>,
        hv: Vec<f64>,
        lv: Vec<f64>,
        he_nsr: Option<f64>,
        le_nsr: Option<f64>,
        modal_strengths_nsr: Vec<f64>,
        hv_nsr: Vec<f64>,
        lv_nsr: Vec<f64>,
    ) -> Self {
        PyInterior {
            inner: stress::Interior {
                viscosity,
                rigidity,
                surface_gravity,
                radius,
                eccentricity,
                he,
                le,
                modal_strengths,
                hv,
                lv,
                he_nsr,
                le_nsr,
                modal_strengths_nsr,
                hv_nsr,
                lv_nsr,
            },
        }
    }
}

/// Points along a cycloid: the columns of the curve DataFrame that the fit uses.
#[pyclass(name = "Curve", module = "cycloid_core", frozen)]
#[derive(Clone)]
pub struct PyCurve {
    pub inner: matching::Curve,
}

#[pymethods]
impl PyCurve {
    #[new]
    fn new(
        point_number: PyReadonlyArray1<'_, i64>,
        lon: PyReadonlyArray1<'_, f64>,
        lat: PyReadonlyArray1<'_, f64>,
        heading: PyReadonlyArray1<'_, f64>,
        arc_number: PyReadonlyArray1<'_, i64>,
        is_cusp: PyReadonlyArray1<'_, bool>,
    ) -> PyResult<Self> {
        let inner = matching::Curve::new(
            point_number.as_array().to_vec(),
            lon.as_array().to_vec(),
            lat.as_array().to_vec(),
            heading.as_array().to_vec(),
            arc_number.as_array().to_vec(),
            is_cusp.as_array().to_vec(),
        )
        .map_err(fit_error)?;

        Ok(PyCurve { inner })
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }
}

/// Returns "release" or "debug" so callers can confirm they are not benchmarking an unoptimised build.
#[pyfunction]
fn build_profile() -> &'static str {
    if cfg!(debug_assertions) {
        "debug"
    } else {
        "release"
    }
}

/// Stress (kPa) and heading (radians) at one location and time step. Mirrors `StressEquations.getStress`.
#[pyfunction]
#[pyo3(signature = (interior, e_in, colat, lon, steps, this_step, oblq, phase, nsr_delta))]
#[allow(clippy::too_many_arguments)]
fn get_stress(
    interior: &PyInterior,
    e_in: Option<f64>,
    colat: f64,
    lon: f64,
    steps: f64,
    this_step: f64,
    oblq: f64,
    phase: f64,
    nsr_delta: f64,
) -> PyResult<(f64, f64)> {
    stress::get_stress(&interior.inner, e_in, colat, lon, steps, this_step, oblq, phase, nsr_delta)
        .map_err(stress_error)
}

/// Tidal stress at each lon/lat (degrees west, degrees latitude) for every time step of one orbit, as a dict of
/// columns ordered by lat, lon and time.
#[pyfunction]
#[pyo3(signature = (interior, lon, lat, phase_degrees, eccentricity, obliquity_radians, nsr_radians, tolerance=1.0,
                    steps=360))]
#[allow(clippy::too_many_arguments)]
fn stress_field<'py>(
    py: Python<'py>,
    interior: &PyInterior,
    lon: PyReadonlyArray1<'py, f64>,
    lat: PyReadonlyArray1<'py, f64>,
    phase_degrees: f64,
    eccentricity: f64,
    obliquity_radians: f64,
    nsr_radians: f64,
    tolerance: f64,
    steps: usize,
) -> PyResult<Bound<'py, PyDict>> {
    let lon = lon.as_array().to_vec();
    let lat = lat.as_array().to_vec();
    if lon.len() != lat.len() {
        return Err(PyValueError::new_err("lon and lat must have the same length"));
    }

    let params = FieldParams {
        phase_deg: phase_degrees,
        eccentricity,
        obliquity_rad: obliquity_radians,
        nsr_rad: nsr_radians,
        steps,
    };
    let interior = &interior.inner;
    let field = py.detach(|| stress::stress_field(interior, &lon, &lat, &params, tolerance)).map_err(stress_error)?;

    field_columns(py, field)
}

fn field_columns(py: Python<'_>, field: stress::StressField) -> PyResult<Bound<'_, PyDict>> {
    let columns = PyDict::new(py);
    columns.set_item("lon", field.lon.into_pyarray(py))?;
    columns.set_item("lat", field.lat.into_pyarray(py))?;
    columns.set_item("stress", field.stress.into_pyarray(py))?;
    columns.set_item("heading", field.heading.into_pyarray(py))?;
    columns.set_item("headingCategory", field.heading_category.into_pyarray(py))?;
    columns.set_item("deltaStress", field.delta_stress.into_pyarray(py))?;
    columns.set_item("time", field.time.into_pyarray(py))?;
    Ok(columns)
}

/// Fits each arc (an n×2 array of lon/lat points) with Bézier curves and resamples the result. Returns the columns of
/// `fitting.create_cycloid_bezier`.
#[pyfunction]
#[pyo3(signature = (arcs, points_per_curve, max_error, tolerance=1.0))]
fn create_cycloid_bezier<'py>(
    py: Python<'py>,
    arcs: Vec<PyReadonlyArray2<'py, f64>>,
    points_per_curve: usize,
    max_error: f64,
    tolerance: f64,
) -> PyResult<Bound<'py, PyDict>> {
    if points_per_curve == 0 {
        return Err(PyValueError::new_err("points_per_curve must be at least 1"));
    }

    let mut arc_points: Vec<Vec<bezier::Point>> = Vec::with_capacity(arcs.len());
    for arc in &arcs {
        let arc = arc.as_array();
        if arc.ncols() != 2 {
            return Err(PyValueError::new_err("each arc must be an array with two columns (lon, lat)"));
        }
        arc_points.push(arc.rows().into_iter().map(|row| [row[0], row[1]]).collect());
    }

    let curve = py
        .detach(|| bezier::create_cycloid_bezier(&arc_points, points_per_curve, max_error, tolerance))
        .map_err(|error| PyValueError::new_err(error.to_string()))?;

    let columns = PyDict::new(py);
    columns.set_item("pointNumber", curve.point_number.into_pyarray(py))?;
    columns.set_item("lon", curve.lon.into_pyarray(py))?;
    columns.set_item("lat", curve.lat.into_pyarray(py))?;
    columns.set_item("heading", curve.heading.into_pyarray(py))?;
    columns.set_item("headingCategory", curve.heading_category.into_pyarray(py))?;
    columns.set_item("isCusp", curve.is_cusp.into_pyarray(py))?;
    columns.set_item("arcNumber", curve.arc_number.into_pyarray(py))?;
    Ok(columns)
}

/// Loss and per-point errors of `batch` for normalized parameters (phase, obliquity and optionally longitude).
/// Cusps are taken from `dataset`. Mirrors `fitting.calc_stress_parameter_errors`.
#[pyfunction]
#[pyo3(signature = (interior, batch, dataset, params, shift_cusps=false))]
fn point_errors<'py>(
    py: Python<'py>,
    interior: &PyInterior,
    batch: &PyCurve,
    dataset: &PyCurve,
    params: Vec<f64>,
    shift_cusps: bool,
) -> PyResult<(f64, Bound<'py, PyArray1<f64>>)> {
    let (interior, batch, dataset) = (&interior.inner, &batch.inner, &dataset.inner);
    let evaluation = py
        .detach(|| {
            let model = ModelParams::from_normalized(&params)?;
            Evaluator::new(interior).evaluate(batch, &dataset.cusps(), &model, shift_cusps)
        })
        .map_err(fit_error)?;

    Ok((evaluation.loss, evaluation.errors.into_pyarray(py)))
}

/// Loss, central finite-difference gradient and per-point errors. Mirrors `fitting.test_stress_parameters`.
#[pyfunction]
#[allow(clippy::type_complexity)]
fn loss_and_gradient<'py>(
    py: Python<'py>,
    interior: &PyInterior,
    batch: &PyCurve,
    dataset: &PyCurve,
    params: Vec<f64>,
    gradient_step: f64,
) -> PyResult<(f64, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
    let (interior, batch, dataset) = (&interior.inner, &batch.inner, &dataset.inner);
    let (loss, gradient, errors) = py
        .detach(|| Evaluator::new(interior).loss_and_gradient(batch, &dataset.cusps(), &params, gradient_step))
        .map_err(fit_error)?;

    Ok((loss, gradient.into_pyarray(py), errors.into_pyarray(py)))
}

/// The matched points of a curve with their fit metrics, for `fitting.match_stresses`.
struct MatchedCurve {
    loss: f64,
    point_number: Vec<i64>,
    lon: Vec<f64>,
    lat: Vec<f64>,
    time: Vec<i64>,
    observed_heading: Vec<f64>,
    stress_heading: Vec<f64>,
    stress: Vec<f64>,
    delta_heading: Vec<f64>,
    is_cusp: Vec<bool>,
    arc_number: Vec<i64>,
    delta_stress: Vec<f64>,
    overall_max_stress: Vec<f64>,
    stress_pct_of_max: Vec<f64>,
    stress_error: Vec<f64>,
    time_error: Vec<f64>,
    metrics: metrics::FitMetrics,
}

fn match_curve(
    interior: &stress::Interior,
    curve: &matching::Curve,
    params_degrees: &[f64],
    field_path: Option<&Path>,
    interrupted: &dyn Fn() -> bool,
) -> Result<MatchedCurve, MatchError> {
    let model = ModelParams::from_degrees(params_degrees)?;
    let evaluation = Evaluator::new(interior).evaluate(curve, &curve.cusps(), &model, true)?;

    let rows = &evaluation.rows;
    let matches = &evaluation.matches;
    let lon: Vec<f64> = rows.iter().map(|&row| curve.lon[row] + model.longitude_deg).collect();
    let lat: Vec<f64> = rows.iter().map(|&row| curve.lat[row]).collect();
    let observed_heading: Vec<f64> = rows.iter().map(|&row| curve.heading[row]).collect();
    let arc_number: Vec<i64> = rows.iter().map(|&row| curve.arc_number[row]).collect();
    let stress: Vec<f64> = matches.iter().map(|found| found.stress).collect();

    let metrics =
        metrics::fit_metrics(&lon, &lat, &observed_heading, &stress, &arc_number, interior.radius / 1000.0);

    if let Some(path) = field_path {
        let shifted: Vec<f64> = curve.lon.iter().map(|lon| lon + model.longitude_deg).collect();
        fieldfile::write_stress_field_unless(
            path,
            interior,
            &shifted,
            &curve.lat,
            &model.field_params(),
            1.0,
            interrupted,
        )
        .map_err(MatchError::File)?;
    }

    Ok(MatchedCurve {
        loss: evaluation.loss,
        point_number: rows.iter().map(|&row| curve.point_number[row]).collect(),
        lon,
        lat,
        time: matches.iter().map(|found| found.time as i64).collect(),
        observed_heading,
        stress_heading: matches.iter().map(|found| found.heading).collect(),
        stress,
        delta_heading: matches.iter().map(|found| found.delta_heading).collect(),
        is_cusp: rows.iter().map(|&row| curve.is_cusp[row]).collect(),
        arc_number,
        delta_stress: matches.iter().map(|found| found.delta_stress).collect(),
        overall_max_stress: matches.iter().map(|found| found.overall_max_stress).collect(),
        stress_pct_of_max: matches.iter().map(|found| found.stress_pct_of_max).collect(),
        stress_error: vec![evaluation.stress_error; rows.len()],
        time_error: evaluation.time_errors,
        metrics,
    })
}

/// Matches every point of a curve against the stress field for parameters in degrees (phase, obliquity and
/// optionally a longitude offset). Returns the columns of `fitting.match_stresses` and the loss. With `field_path`
/// the full stress field of the curve is also written there as a gzip-compressed CSV; the file appears under that
/// name only once it is complete.
#[pyfunction]
#[pyo3(signature = (interior, curve, params_degrees, field_path=None))]
fn match_stresses<'py>(
    py: Python<'py>,
    interior: &PyInterior,
    curve: &PyCurve,
    params_degrees: Vec<f64>,
    field_path: Option<PathBuf>,
) -> PyResult<(Bound<'py, PyDict>, f64)> {
    let (interior, curve) = (&interior.inner, &curve.inner);
    let interrupt = Interrupt::new();
    let matched = match py
        .detach(|| match_curve(interior, curve, &params_degrees, field_path.as_deref(), &|| interrupt.pending()))
    {
        Ok(matched) => matched,
        Err(error) => return Err(error.into_py(interrupt)),
    };

    let columns = PyDict::new(py);
    columns.set_item("pointNumber", matched.point_number.into_pyarray(py))?;
    columns.set_item("lon", matched.lon.into_pyarray(py))?;
    columns.set_item("lat", matched.lat.into_pyarray(py))?;
    columns.set_item("time", matched.time.into_pyarray(py))?;
    columns.set_item("heading_x", matched.observed_heading.into_pyarray(py))?;
    columns.set_item("heading_y", matched.stress_heading.into_pyarray(py))?;
    columns.set_item("stress", matched.stress.into_pyarray(py))?;
    columns.set_item("deltaHeading", matched.delta_heading.into_pyarray(py))?;
    columns.set_item("isCusp", matched.is_cusp.into_pyarray(py))?;
    columns.set_item("arcNumber", matched.arc_number.into_pyarray(py))?;
    columns.set_item("deltaStress", matched.delta_stress.into_pyarray(py))?;
    columns.set_item("overallMaxStress", matched.overall_max_stress.into_pyarray(py))?;
    columns.set_item("stressPctOfMax", matched.stress_pct_of_max.into_pyarray(py))?;
    columns.set_item("stressError", matched.stress_error.into_pyarray(py))?;
    columns.set_item("timeError", matched.time_error.into_pyarray(py))?;
    columns.set_item("segLengthKm", matched.metrics.seg_length_km.into_pyarray(py))?;
    columns.set_item("segLengthKmReverse", matched.metrics.seg_length_km_reverse.into_pyarray(py))?;
    columns.set_item("cumulativeCycloidLength", matched.metrics.cumulative_cycloid_length.into_pyarray(py))?;
    columns
        .set_item("cumulativeCycloidLengthReverse", matched.metrics.cumulative_cycloid_length_reverse.into_pyarray(py))?;
    columns.set_item("cumulativeArcLength", matched.metrics.cumulative_arc_length.into_pyarray(py))?;
    columns.set_item("cumulativeArcLengthReverse", matched.metrics.cumulative_arc_length_reverse.into_pyarray(py))?;
    columns.set_item("KStress", matched.metrics.k_stress.into_pyarray(py))?;
    columns.set_item("KStressReverse", matched.metrics.k_stress_reverse.into_pyarray(py))?;
    columns.set_item("headingChangeRate", matched.metrics.heading_change_rate.into_pyarray(py))?;
    columns.set_item("headingAcceleration", matched.metrics.heading_acceleration.into_pyarray(py))?;

    Ok((columns, matched.loss))
}

/// Rows of equal width as a 2-D array; an empty set of rows keeps the given width.
fn rows_to_array<'py>(py: Python<'py>, rows: Vec<Vec<f64>>, width: usize) -> Bound<'py, PyArray2<f64>> {
    let count = rows.len();
    let values: Vec<f64> = rows.into_iter().flatten().collect();
    Array2::from_shape_vec((count, width), values).expect("rows have the same width").into_pyarray(py)
}

/// Fits normalized parameters to a curve with the Adam loop of `fitting.Adam.minimize`, using the objective of
/// `fitting.test_stress_parameters`.
///
/// Each constraint is `(min_value, max_value, wrap, unstick)`. `rescore_count` of `None` picks the best case by
/// batch loss; a number re-scores that many lowest batch losses (plus the last iteration) on the whole curve.
/// Batches are drawn from `seed` unless `batch_indices` gives the curve rows of each iteration. An interrupt ends
/// the fit with `KeyboardInterrupt`.
///
/// Returns a dict with `losses`, `history` (loss then parameters per iteration), `best_loss`, `best_parameters`,
/// `best_batch_loss` (None unless the best case was re-scored), `final_loss` and `final_parameters`.
#[pyfunction]
#[pyo3(signature = (interior, curve, starting_params, constraints, *, alpha, beta1, beta2, epsilon, decay,
                    batch_size, threshold, max_iterations, patience, loss_window, min_improvement, gradient_step,
                    rescore_count, seed, batch_indices=None))]
#[allow(clippy::too_many_arguments)]
fn adam_minimize<'py>(
    py: Python<'py>,
    interior: &PyInterior,
    curve: &PyCurve,
    starting_params: Vec<f64>,
    constraints: Vec<(Option<f64>, Option<f64>, bool, bool)>,
    alpha: f64,
    beta1: f64,
    beta2: f64,
    epsilon: f64,
    decay: f64,
    batch_size: usize,
    threshold: f64,
    max_iterations: usize,
    patience: Option<usize>,
    loss_window: usize,
    min_improvement: f64,
    gradient_step: f64,
    rescore_count: Option<usize>,
    seed: u64,
    batch_indices: Option<PyReadonlyArray2<'py, i64>>,
) -> PyResult<Bound<'py, PyDict>> {
    let adam = Adam { alpha, beta1, beta2, epsilon, decay };
    let constraints: Vec<Constraint> = constraints
        .into_iter()
        .map(|(min_value, max_value, wrap, unstick)| Constraint { min_value, max_value, wrap, unstick })
        .collect();
    let options = FitOptions {
        batch_size,
        gradient_step,
        rescore_count,
        rules: StopRules { threshold, max_iterations, patience, loss_window, min_improvement },
    };

    let batch_rows = match batch_indices {
        Some(indices) => {
            let mut batches = Vec::with_capacity(indices.as_array().nrows());
            for row in indices.as_array().rows() {
                let rows: Result<Vec<usize>, _> = row.iter().map(|&index| usize::try_from(index)).collect();
                batches.push(rows.map_err(|_| PyValueError::new_err("batch_indices must not be negative"))?);
            }
            Some(batches)
        }
        None => None,
    };

    let (interior, curve) = (&interior.inner, &curve.inner);
    let interrupt = Interrupt::new();
    let fit = match py.detach(|| {
        optimizer::minimize_unless(
            interior,
            curve,
            &starting_params,
            &constraints,
            &adam,
            &options,
            seed,
            batch_rows.as_deref(),
            &|| interrupt.pending(),
        )
    }) {
        Ok(fit) => fit,
        Err(FitError::Interrupted) => return Err(interrupt.into_error()),
        Err(error) => return Err(fit_error(error)),
    };

    let trajectory = &fit.trajectory;
    let history: Vec<Vec<f64>> = (0..trajectory.iterations())
        .map(|iteration| {
            let mut row = Vec::with_capacity(trajectory.width + 1);
            row.push(trajectory.losses[iteration]);
            row.extend_from_slice(trajectory.params_at(iteration));
            row
        })
        .collect();

    let result = PyDict::new(py);
    result.set_item("history", rows_to_array(py, history, starting_params.len() + 1))?;
    result.set_item("losses", fit.trajectory.losses.into_pyarray(py))?;
    result.set_item("best_loss", fit.best.loss)?;
    result.set_item("best_parameters", fit.best.parameters.into_pyarray(py))?;
    result.set_item("best_batch_loss", fit.best.batch_loss)?;
    result.set_item("final_loss", fit.last.loss)?;
    result.set_item("final_parameters", fit.last.parameters.into_pyarray(py))?;
    Ok(result)
}

/// Re-ranks optimizer iterations (rows of loss then normalized parameters) by their loss on the whole curve.
/// Mirrors `fitting.rank_fits_on_full_curve`.
#[pyfunction]
fn rank_fits<'py>(
    py: Python<'py>,
    interior: &PyInterior,
    curve: &PyCurve,
    history: PyReadonlyArray2<'py, f64>,
    candidates: usize,
    min_separation: f64,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let width = history.as_array().ncols();
    if width < 3 {
        return Err(PyValueError::new_err("history needs a loss column followed by 2 or 3 parameter columns"));
    }

    let rows: Vec<Vec<f64>> = history.as_array().rows().into_iter().map(|row| row.to_vec()).collect();
    let (interior, curve) = (&interior.inner, &curve.inner);
    let ranked =
        py.detach(|| optimizer::rank_fits(interior, curve, &rows, candidates, min_separation)).map_err(fit_error)?;

    Ok(rows_to_array(py, ranked, width))
}

#[pymodule]
fn cycloid_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyInterior>()?;
    m.add_class::<PyCurve>()?;
    m.add_function(wrap_pyfunction!(build_profile, m)?)?;
    m.add_function(wrap_pyfunction!(get_stress, m)?)?;
    m.add_function(wrap_pyfunction!(stress_field, m)?)?;
    m.add_function(wrap_pyfunction!(create_cycloid_bezier, m)?)?;
    m.add_function(wrap_pyfunction!(point_errors, m)?)?;
    m.add_function(wrap_pyfunction!(loss_and_gradient, m)?)?;
    m.add_function(wrap_pyfunction!(match_stresses, m)?)?;
    m.add_function(wrap_pyfunction!(adam_minimize, m)?)?;
    m.add_function(wrap_pyfunction!(rank_fits, m)?)?;
    Ok(())
}
