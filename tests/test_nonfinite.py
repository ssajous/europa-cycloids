"""NaN and infinite inputs must be treated by the Rust backend as the Python reference treats them.

The reference raises a ValueError as soon as a NaN reaches the stress field of a point it evaluates (a batch point or
a cusp), and leaves out a point whose observed heading is not a number.
"""
import numpy as np
import pytest

import backend
import fitting
import StressTools as tools

PARAMS = np.array([0.3, 0.5])
BAD_VALUES = [np.nan, np.inf]

CONSTRAINTS = [dict(minValue=0, maxValue=1, wrapValue=True), dict(minValue=0, maxValue=1)]

# Rows of the alex curve: the batch is rows 0 to 15, of which row 0 is a cusp
BATCH_ROWS = 16
BATCH_CUSP = 0
CUSP_OUTSIDE_BATCH = 99
PLAIN_ROW_OUTSIDE_BATCH = 16


@pytest.fixture(scope='module')
def alex(cycloids):
    curve = cycloids['alex'].curve
    assert curve['isCusp'].iloc[BATCH_CUSP] and curve['isCusp'].iloc[CUSP_OUTSIDE_BATCH]
    assert not curve['isCusp'].iloc[PLAIN_ROW_OUTSIDE_BATCH]
    return curve


def with_value(frame, column, row, value):
    changed = frame.copy()
    changed.iloc[row, changed.columns.get_loc(column)] = value
    return changed


def without_cusp_headings(frame, value, keep=0):
    """Replaces the heading of every cusp but the last `keep`."""
    cusp_rows = np.flatnonzero(frame['isCusp'].to_numpy())
    changed = frame.copy()
    changed.iloc[cusp_rows[:len(cusp_rows) - keep], changed.columns.get_loc('heading')] = value
    return changed


def with_param(index, value, length=2):
    params = np.array([0.3, 0.5, 0.2][:length])
    params[index] = value
    return params


def errors(batch, dataset, params, interior):
    loss, point_errors = fitting.calc_stress_parameter_errors(batch, dataset, params, interior)
    return [loss, point_errors]


def objective(batch, dataset, params, interior):
    return list(fitting.test_stress_parameters(batch, dataset, params, None, None, interior))


def matched(batch, params_degrees, interior):
    frame, loss = fitting.match_stresses(batch, params_degrees, interior)
    return [loss, frame['pointNumber'], frame['time'], frame['deltaHeading']]


def field(interior, points, phase=100.0, eccentricity=0.01, obliquity=0.01, tolerance=1):
    frame = tools.build_simon_stress_field(interior, points[['lon', 'lat']], phase, eccentricity, obliquity, 0,
                                           tolerance=tolerance)
    return [frame['stress'], frame['heading']]


def fit(dataset, start, interior):
    result = fitting.Adam(alpha=0.05, decay=0.05).minimize(
        fitting.test_stress_parameters, dataset, list(start), interior, constraints=CONSTRAINTS, batch_size=16,
        max_iterations=3, patience=None, info_frequency=10_000, seed=1)
    return [result[0]]


def ranked(dataset, bad, interior):
    history = np.array([[50.0, 0.3, 0.5], [40.0, bad, 0.5], [45.0, 0.6, 0.2]])
    return [fitting.rank_fits_on_full_curve(history, dataset, interior, candidates=3)]


# name -> (what the reference does, call taking (curve, interior, bad value))
CASES = {
    'phase': ('raises', lambda curve, interior, bad: errors(curve.iloc[:BATCH_ROWS], curve, with_param(0, bad),
                                                             interior)),
    'obliquity': ('raises', lambda curve, interior, bad: errors(curve.iloc[:BATCH_ROWS], curve, with_param(1, bad),
                                                                 interior)),
    'longitude': ('raises', lambda curve, interior, bad: errors(curve.iloc[:BATCH_ROWS], curve,
                                                                 with_param(2, bad, length=3), interior)),
    'objective phase': ('raises', lambda curve, interior, bad: objective(curve.iloc[:BATCH_ROWS], curve,
                                                                         with_param(0, bad), interior)),
    'batch lon': ('raises', lambda curve, interior, bad: errors(with_value(curve.iloc[:BATCH_ROWS], 'lon', 3, bad),
                                                                 curve, PARAMS, interior)),
    'batch lat': ('raises', lambda curve, interior, bad: errors(with_value(curve.iloc[:BATCH_ROWS], 'lat', 3, bad),
                                                                 curve, PARAMS, interior)),
    'cusp lon outside the batch': ('raises', lambda curve, interior, bad: errors(
        curve.iloc[:BATCH_ROWS], with_value(curve, 'lon', CUSP_OUTSIDE_BATCH, bad), PARAMS, interior)),
    'cusp lat outside the batch': ('raises', lambda curve, interior, bad: errors(
        curve.iloc[:BATCH_ROWS], with_value(curve, 'lat', CUSP_OUTSIDE_BATCH, bad), PARAMS, interior)),
    'plain row lon outside the batch': ('value', lambda curve, interior, bad: errors(
        curve.iloc[:BATCH_ROWS], with_value(curve, 'lon', PLAIN_ROW_OUTSIDE_BATCH, bad), PARAMS, interior)),
    'batch heading': ('value', lambda curve, interior, bad: errors(
        with_value(curve.iloc[:BATCH_ROWS], 'heading', 3, bad), curve, PARAMS, interior)),
    'objective batch heading': ('value', lambda curve, interior, bad: objective(
        with_value(curve.iloc[:BATCH_ROWS], 'heading', 3, bad), curve, PARAMS, interior)),
    'cusp heading outside the batch': ('value', lambda curve, interior, bad: errors(
        curve.iloc[:BATCH_ROWS], with_value(curve, 'heading', CUSP_OUTSIDE_BATCH, bad), PARAMS, interior)),
    'cusp heading in the batch': ('value', lambda curve, interior, bad: errors(
        with_value(curve.iloc[:BATCH_ROWS], 'heading', BATCH_CUSP, bad),
        with_value(curve, 'heading', BATCH_CUSP, bad), PARAMS, interior)),
    'most cusp headings': ('value', lambda curve, interior, bad: errors(
        curve.iloc[20:36], without_cusp_headings(curve, bad, keep=2), PARAMS, interior)),
    'full curve heading': ('value', lambda curve, interior, bad: [fitting.calc_full_curve_loss(
        with_value(curve, 'heading', 40, bad), PARAMS, interior)]),
    'match_stresses phase': ('raises', lambda curve, interior, bad: matched(curve.iloc[:BATCH_ROWS], [bad, 0.5],
                                                                            interior)),
    'match_stresses longitude': ('raises', lambda curve, interior, bad: matched(curve.iloc[:BATCH_ROWS],
                                                                                [100.0, 0.5, bad], interior)),
    'match_stresses lon': ('raises', lambda curve, interior, bad: matched(
        with_value(curve.iloc[:BATCH_ROWS], 'lon', 3, bad), [100.0, 0.5], interior)),
    'match_stresses heading': ('value', lambda curve, interior, bad: matched(
        with_value(curve.iloc[:BATCH_ROWS], 'heading', 3, bad), [100.0, 0.5], interior)),
    'field lon': ('raises', lambda curve, interior, bad: field(
        interior, with_value(curve.iloc[:BATCH_ROWS], 'lon', 3, bad))),
    'field lat with a float tolerance': ('raises', lambda curve, interior, bad: field(
        interior, with_value(curve.iloc[:BATCH_ROWS], 'lat', 3, bad), tolerance=1.0)),
    'field phase with a float tolerance': ('raises', lambda curve, interior, bad: field(
        interior, curve.iloc[:BATCH_ROWS], phase=bad, tolerance=1.0)),
    'field obliquity': ('raises', lambda curve, interior, bad: field(interior, curve.iloc[:BATCH_ROWS],
                                                                      obliquity=bad)),
    'field eccentricity': ('raises', lambda curve, interior, bad: field(interior, curve.iloc[:BATCH_ROWS],
                                                                         eccentricity=bad)),
    'fit start': ('raises', lambda curve, interior, bad: fit(curve, with_param(0, bad), interior)),
    'ranked parameter': ('raises', lambda curve, interior, bad: ranked(curve, bad, interior)),
}


def outcome(backend_name, call, curve, interior, bad):
    with backend.using(backend_name):
        try:
            return 'value', [np.asarray(part, dtype=float) for part in call(curve, interior, bad)]
        except ValueError:
            return 'raises', None


@pytest.mark.parametrize('bad', BAD_VALUES, ids=str)
@pytest.mark.parametrize('case', CASES)
def test_not_a_number_is_treated_as_in_python(alex, interior, case, bad):
    expected_kind, call = CASES[case]

    reference_kind, reference = outcome('python', call, alex, interior, bad)
    assert reference_kind == expected_kind

    kind, result = outcome('rust', call, alex, interior, bad)
    assert kind == expected_kind

    if expected_kind == 'value':
        assert len(result) == len(reference)
        for actual, expected in zip(result, reference):
            assert actual.shape == expected.shape
            assert not np.isnan(expected).any()
            np.testing.assert_allclose(actual, expected, rtol=1e-8, atol=1e-9)


@pytest.mark.parametrize('bad', BAD_VALUES, ids=str)
def test_no_cusp_with_a_heading_is_an_error(alex, interior, bad):
    dataset = without_cusp_headings(alex, bad)

    # The reference fails on a missing value; the Rust backend says what is wrong
    with backend.using('python'):
        with pytest.raises(TypeError):
            fitting.calc_stress_parameter_errors(alex.iloc[20:36], dataset, PARAMS, interior)
    with backend.using('rust'):
        with pytest.raises(ValueError, match='no cusp'):
            fitting.calc_stress_parameter_errors(alex.iloc[20:36], dataset, PARAMS, interior)


def test_error_names_the_bad_parameters(alex, interior):
    with backend.using('rust'):
        with pytest.raises(ValueError, match=r'got \[NaN, 0\.5\]'):
            fitting.calc_stress_parameter_errors(alex.iloc[:BATCH_ROWS], alex, np.array([np.nan, 0.5]), interior)


def test_a_failed_match_does_not_leave_a_stress_field_file(alex, interior, tmp_path):
    path = tmp_path / 'field.csv.gz'

    with backend.using('rust'):
        with pytest.raises(ValueError):
            fitting.match_stresses(with_value(alex.iloc[:BATCH_ROWS], 'lon', 3, np.nan), [100.0, 0.5], interior,
                                   save_stress_field=True, path=path)

    assert list(tmp_path.iterdir()) == []
