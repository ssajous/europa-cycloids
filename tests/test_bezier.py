"""The Rust Bézier arc fitting must reproduce the curves built by the Python reference."""
import numpy as np
import pandas as pd
import pytest

import backend
import cycloidData
import fitting

CYCLOID_NAMES = ['alex', 'carly', 'cilicia', 'delphi', 'dirk', 'mira', 'odessa', 'sidon', 'tyrrel', 'yaphet']


def load_curve(backend_name, name, points_per_curve):
    with backend.using(backend_name):
        _, curve, _ = getattr(cycloidData, f'load_{name}')(points_per_curve)
    return curve


@pytest.mark.parametrize('points_per_curve', [100, 1000])
@pytest.mark.parametrize('name', CYCLOID_NAMES)
def test_curves_match_python(name, points_per_curve):
    expected = load_curve('python', name, points_per_curve)
    actual = load_curve('rust', name, points_per_curve)

    assert list(actual.columns) == list(expected.columns)
    assert actual.shape == expected.shape
    assert list(actual.dtypes) == list(expected.dtypes)
    assert actual.index.equals(expected.index)

    for column in ['pointNumber', 'headingCategory', 'isCusp', 'arcNumber']:
        assert (actual[column] == expected[column]).all(), column

    for column in ['lon', 'lat', 'heading']:
        np.testing.assert_allclose(actual[column], expected[column], rtol=1e-9, atol=1e-9, err_msg=column)


def test_arc_split_into_several_beziers_matches_python():
    # A tight error bound forces the fitter to split the arc recursively and to run the reparameterisation loop
    lon = np.linspace(10, 30, 25)
    arc = pd.DataFrame({'lon': lon, 'lat': 15 + 2 * np.sin(lon / 2.0) + 0.3 * np.cos(lon * 1.7)})

    with backend.using('python'):
        expected = fitting.create_cycloid_bezier([arc, arc.iloc[::-1]], points_per_curve=20, max_error=0.01)
    with backend.using('rust'):
        actual = fitting.create_cycloid_bezier([arc, arc.iloc[::-1]], points_per_curve=20, max_error=0.01)

    assert len(expected) > 40, 'expected the arcs to be split into more than one Bézier each'
    pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-8, atol=1e-8)


def test_rust_backend_does_not_call_python_fitter(monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError('Python reference was called under the Rust backend')

    monkeypatch.setattr(fitting, 'create_cycloid_bezier_py', fail, raising=False)
    monkeypatch.setattr(fitting, 'fit_arc', fail)

    assert len(load_curve('rust', 'alex', 100)) == 300


def test_arc_with_one_point_raises():
    arc = pd.DataFrame({'lon': [1.0], 'lat': [2.0]})

    with backend.using('rust'), pytest.raises(ValueError, match='at least two points'):
        fitting.create_cycloid_bezier([arc])
