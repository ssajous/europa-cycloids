"""Bridge between the notebooks' pandas objects and the Rust extension module `cycloid_core`.

This is the only module that imports `cycloid_core`. Each function here has the same inputs and outputs as the Python
function it stands in for; `fitting` and `StressTools` call these when `backend.use_rust()` is true.
"""
import numpy as np
import pandas as pd

import cycloid_core


def _floats(values):
    return [float(value) for value in values]


def _optional_float(value):
    return None if value is None else float(value)


def to_interior(interior) -> 'cycloid_core.Interior':
    """Converts a `utils.Interior` into the Rust interior structure."""
    return cycloid_core.Interior(
        viscosity=float(interior.viscosity),
        rigidity=float(interior.rigidity),
        surface_gravity=float(interior.surface_gravity),
        radius=float(interior.radius),
        eccentricity=float(interior.eccentricity),
        he=float(interior.he),
        le=float(interior.le),
        modal_strengths=_floats(interior.modal_strengths),
        hv=_floats(interior.hv),
        lv=_floats(interior.lv),
        he_nsr=_optional_float(interior.he_NSR),
        le_nsr=_optional_float(interior.le_NSR),
        modal_strengths_nsr=_floats(interior.modal_strengths_nsr),
        hv_nsr=_floats(interior.hv_NSR),
        lv_nsr=_floats(interior.lv_NSR),
    )


def _column(frame: pd.DataFrame, name: str, dtype=np.float64) -> np.ndarray:
    return np.ascontiguousarray(frame[name].to_numpy(), dtype=dtype)


def _is_integer(value) -> bool:
    return isinstance(value, (int, np.integer)) and not isinstance(value, bool)


def build_simon_stress_field(interior, point_frame, phase_degrees, eccentricity, obliquity_radians, nsr_radians,
                             tolerance=1, steps=360) -> pd.DataFrame:
    """Rust version of `StressTools.build_simon_stress_field`."""
    columns = cycloid_core.stress_field(
        to_interior(interior),
        _column(point_frame, 'lon'),
        _column(point_frame, 'lat'),
        float(phase_degrees),
        float(eccentricity),
        float(obliquity_radians),
        float(nsr_radians),
        tolerance=float(tolerance),
        steps=int(steps))

    field = pd.DataFrame(columns)
    if _is_integer(tolerance):
        # An integer tolerance gives integer heading categories in the Python version
        field['headingCategory'] = field['headingCategory'].astype(np.int64)

    return field


def create_cycloid_bezier(arcs, points_per_curve=100, max_error=0.05) -> pd.DataFrame:
    """Rust version of `fitting.create_cycloid_bezier`."""
    arc_points = [np.ascontiguousarray(np.array(arc), dtype=np.float64) for arc in arcs]
    columns = cycloid_core.create_cycloid_bezier(arc_points, int(points_per_curve), float(max_error))

    curve = pd.DataFrame(columns)
    curve['headingCategory'] = curve['headingCategory'].astype(np.int64)

    return curve


def to_curve(frame: pd.DataFrame) -> 'cycloid_core.Curve':
    """Converts a curve DataFrame (or any subset of its rows) into the Rust curve structure."""
    return cycloid_core.Curve(
        _column(frame, 'pointNumber', np.int64),
        _column(frame, 'lon'),
        _column(frame, 'lat'),
        _column(frame, 'heading'),
        _column(frame, 'arcNumber', np.int64),
        _column(frame, 'isCusp', np.bool_))


def _params(params) -> list:
    return [float(value) for value in np.asarray(params, dtype=np.float64).ravel()]


def calc_stress_parameter_errors(batch, dataset, params, interior):
    """Rust version of `fitting.calc_stress_parameter_errors`."""
    loss, errors = cycloid_core.point_errors(to_interior(interior), to_curve(batch), to_curve(dataset),
                                             _params(params))

    return np.float64(loss), errors


def test_stress_parameters(batch, dataset, params, interior, gradient_step):
    """Rust version of `fitting.test_stress_parameters`."""
    loss, gradient, errors = cycloid_core.loss_and_gradient(to_interior(interior), to_curve(batch),
                                                            to_curve(dataset), _params(params),
                                                            float(gradient_step))

    return np.float64(loss), gradient, errors


# Not a test: keep pytest from collecting it if a test module imports this one with `from ... import *`
test_stress_parameters.__test__ = False


def calc_full_curve_losses(dataset, params_rows, interior) -> np.ndarray:
    """The loss on the whole dataset for each row of normalized parameters."""
    rows = np.ascontiguousarray(np.atleast_2d(np.asarray(params_rows, dtype=np.float64)))

    return cycloid_core.full_curve_losses(to_interior(interior), to_curve(dataset), rows)


def match_stresses(batch, params, interior, save_stress_field=False, path='./output/stressfield.csv.gz'):
    """Rust version of `fitting.match_stresses`. `params` are in degrees: phase, obliquity and optionally longitude."""
    columns, loss, field = cycloid_core.match_stresses(to_interior(interior), to_curve(batch), _params(params),
                                                       with_field=bool(save_stress_field))

    if save_stress_field:
        field = pd.DataFrame(field)
        field['headingCategory'] = field['headingCategory'].astype(np.int64)
        field.to_csv(path, index=False, compression='gzip')

    return pd.DataFrame(columns), np.float64(loss)
