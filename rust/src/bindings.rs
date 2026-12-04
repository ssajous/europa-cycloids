//! PyO3 bindings: the `cycloid_core` Python module.
//!
//! Functions take and return NumPy arrays; `src/rust_backend.py` turns those into the DataFrames the notebooks use.
//! Anything that can run for more than a few microseconds releases the GIL.

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::bezier;
use crate::matching::{self, Evaluator, FitError, ModelParams};
use crate::stress::{self, FieldParams, StressError};

fn stress_error(error: StressError) -> PyErr {
    PyValueError::new_err(error.to_string())
}

fn fit_error(error: FitError) -> PyErr {
    PyValueError::new_err(error.to_string())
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

/// Loss on the whole curve for each row of normalized parameters.
#[pyfunction]
fn full_curve_losses<'py>(
    py: Python<'py>,
    interior: &PyInterior,
    curve: &PyCurve,
    params: PyReadonlyArray2<'py, f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let rows: Vec<Vec<f64>> = params.as_array().rows().into_iter().map(|row| row.to_vec()).collect();
    let (interior, curve) = (&interior.inner, &curve.inner);
    let losses = py.detach(|| Evaluator::new(interior).full_curve_losses(curve, &rows)).map_err(fit_error)?;

    Ok(losses.into_pyarray(py))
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
    m.add_function(wrap_pyfunction!(full_curve_losses, m)?)?;
    Ok(())
}
