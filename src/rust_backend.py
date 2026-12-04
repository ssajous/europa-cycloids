"""Bridge between the notebooks' pandas objects and the Rust extension module `cycloid_core`.

This is the only module that imports `cycloid_core`. Each function here has the same inputs and outputs as the Python
function it stands in for; `fitting` and `StressTools` call these when `backend.use_rust()` is true.
"""
import os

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
    """
    Rust version of `fitting.match_stresses`. `params` are in degrees: phase, obliquity and optionally longitude.

    The stress field file is written by the extension itself: a curve of 9000 points has a field of 3.2 million rows,
    which takes pandas about half a minute to write.
    """
    field_path = os.fspath(path) if save_stress_field else None
    columns, loss = cycloid_core.match_stresses(to_interior(interior), to_curve(batch), _params(params),
                                                field_path=field_path)

    return pd.DataFrame(columns), np.float64(loss)


def _constraint(constraint) -> tuple:
    return (_optional_float(constraint.get('minValue')), _optional_float(constraint.get('maxValue')),
            bool(constraint.get('wrapValue')), bool(constraint.get('unstick')))


def adam_minimize(adam, dataset, starting_params, interior, constraints, batch_size, threshold, max_iterations,
                  patience, loss_window, min_improvement, rescore_count, gradient_step, seed=None,
                  batch_indices=None):
    """
    Rust version of the `fitting.Adam.minimize` loop with `fitting.test_stress_parameters` as its objective.

    `rescore_count` of None picks the best case by batch loss; a number picks it by re-scoring that many lowest batch
    losses (plus the last iteration) on the whole dataset, as `full_loss_function=fitting.calc_full_curve_loss` does.
    Returns the same tuple as `Adam.minimize`.
    """
    params = _params(starting_params)
    limits = [_constraint(constraints[index]) for index in range(len(params))]

    if seed is None:
        # dtype is given because numpy's default integer is 32 bits on some platforms
        seed = np.random.randint(0, np.iinfo(np.int64).max, dtype=np.int64)
    if batch_indices is not None:
        batch_indices = np.ascontiguousarray(np.atleast_2d(np.asarray(batch_indices)), dtype=np.int64)

    result = cycloid_core.adam_minimize(
        to_interior(interior),
        to_curve(dataset),
        params,
        limits,
        alpha=float(adam.alpha),
        beta1=float(adam.beta1),
        beta2=float(adam.beta2),
        epsilon=float(adam.epsilon),
        decay=float(adam.decay),
        batch_size=int(batch_size),
        threshold=float(threshold),
        max_iterations=int(max_iterations),
        patience=None if patience is None else max(int(patience), 0),
        loss_window=int(loss_window),
        min_improvement=float(min_improvement),
        gradient_step=float(gradient_step),
        rescore_count=None if rescore_count is None else int(rescore_count),
        seed=int(seed) % 2 ** 64,
        batch_indices=batch_indices)

    best_case = dict(loss=np.float64(result['best_loss']), parameters=result['best_parameters'])
    if result['best_batch_loss'] is not None:
        best_case['batchLoss'] = np.float64(result['best_batch_loss'])
    final_case = dict(loss=np.float64(result['final_loss']), parameters=result['final_parameters'])

    return result['losses'], best_case, final_case, result['history']


def rank_fits(history, dataset, interior, candidates=25, min_separation=0.01) -> np.ndarray:
    """Rust version of `fitting.rank_fits_on_full_curve`."""
    rows = np.ascontiguousarray(np.array(history, dtype=np.float64))

    return cycloid_core.rank_fits(to_interior(interior), to_curve(dataset), rows, max(int(candidates), 0),
                                  float(min_separation))
