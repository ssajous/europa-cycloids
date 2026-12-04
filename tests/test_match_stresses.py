"""`fitting.match_stresses` on the Rust backend must reproduce the Python reference, including the fit metrics."""
import numpy as np
import pandas as pd
import pytest

import backend
import fitting
import StressTools as tools

EXPECTED_COLUMNS = [
    'pointNumber', 'lon', 'lat', 'time', 'heading_x', 'heading_y', 'stress', 'deltaHeading', 'isCusp', 'arcNumber',
    'deltaStress', 'overallMaxStress', 'stressPctOfMax', 'stressError', 'timeError', 'segLengthKm',
    'segLengthKmReverse', 'cumulativeCycloidLength', 'cumulativeCycloidLengthReverse', 'cumulativeArcLength',
    'cumulativeArcLengthReverse', 'KStress', 'KStressReverse', 'headingChangeRate', 'headingAcceleration',
]


def match(backend_name, curve, params, interior, **kwargs):
    with backend.using(backend_name):
        data, loss = fitting.match_stresses(curve, params, interior, **kwargs)
    return data.reset_index(drop=True), loss


@pytest.mark.parametrize('params', [[144.0, 0.7], [144.0, 0.7, 30.0], [0, 0, 0]], ids=str)
@pytest.mark.parametrize('name', ['alex', 'tyrrel', 'mira'])
def test_match_stresses_matches_python(interior, cycloids, name, params):
    curve = cycloids[name].curve

    expected, expected_loss = match('python', curve, params, interior)
    actual, actual_loss = match('rust', curve, params, interior)

    assert list(actual.columns) == EXPECTED_COLUMNS == list(expected.columns)
    np.testing.assert_allclose(actual_loss, expected_loss, rtol=1e-9)
    assert (actual['time'] == expected['time']).all()
    pd.testing.assert_frame_equal(actual, expected, check_dtype=False, check_exact=False, rtol=1e-7, atol=1e-9)

    for column in ['pointNumber', 'arcNumber', 'isCusp', 'lon', 'lat', 'stress']:
        assert actual[column].dtype == expected[column].dtype, column


def test_match_stresses_does_not_modify_the_curve(interior, cycloids):
    curve = cycloids['alex'].curve
    before = curve.copy()

    match('rust', curve, [144.0, 0.7, 30.0], interior)

    pd.testing.assert_frame_equal(curve, before)


def test_saved_field_matches_python(interior, cycloids, tmp_path):
    curve = cycloids['alex'].curve.iloc[::10]
    params = [144.0, 0.7, 30.0]

    match('python', curve, params, interior, save_stress_field=True, path=str(tmp_path / 'python.csv.gz'))
    match('rust', curve, params, interior, save_stress_field=True, path=str(tmp_path / 'rust.csv.gz'))

    expected = pd.read_csv(tmp_path / 'python.csv.gz')
    actual = pd.read_csv(tmp_path / 'rust.csv.gz')

    assert list(expected.columns) == ['lon', 'lat', 'stress', 'heading', 'headingCategory', 'deltaStress', 'time',
                                      'overallMaxStress', 'stressPctOfMax']
    assert len(expected) == len(curve) * 360
    pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-9, atol=1e-9)


def test_field_is_not_written_unless_requested(interior, cycloids, tmp_path):
    path = tmp_path / 'field.csv.gz'

    match('rust', cycloids['alex'].curve, [144.0, 0.7], interior, path=str(path))

    assert not path.exists()


def test_rust_backend_does_not_call_python_match(interior, cycloids, monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError('Python reference was called under the Rust backend')

    monkeypatch.setattr(fitting, 'match_stresses_py', fail, raising=False)
    monkeypatch.setattr(fitting, 'find_heading_error', fail)
    monkeypatch.setattr(fitting, 'add_metrics', fail)
    monkeypatch.setattr(tools, 'get_simon_stress_field', fail)

    data, loss = match('rust', cycloids['alex'].curve, [144.0, 0.7], interior)

    assert len(data) == 300 and np.isfinite(loss)
