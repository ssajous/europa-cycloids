"""The Rust stress equations and stress field must reproduce the Python (numba) reference."""
import copy

import numpy as np
import pandas as pd
import pytest

import backend
import StressEquations as simon
import StressTools as tools
import utils


def sample_points(cycloids, names=('alex', 'sidon'), count=8, seed=3):
    frames = [cycloids[name].curve.sample(count, random_state=seed) for name in names]
    return pd.concat(frames, ignore_index=True)


def build_field(backend_name, interior, points, nsr=0.0, tolerance=1):
    with backend.using(backend_name):
        field = tools.build_simon_stress_field(interior, points, 144.0, 0.01, np.radians(0.7), nsr,
                                               is_async=False, tolerance=tolerance)
    return field.reset_index(drop=True)


@pytest.mark.parametrize('nsr', [0.0, 0.1])
def test_get_stress_matches_python(interior, nsr):
    import cycloid_core
    import rust_backend

    rust_interior = rust_backend.to_interior(interior)
    rng = np.random.default_rng(11)

    for _ in range(200):
        colat = rng.uniform(0.05, np.pi - 0.05)
        lon = rng.uniform(0, 2 * np.pi)
        step = int(rng.integers(0, 360))
        oblq = np.radians(rng.uniform(0.1, 1.0))
        phase = rng.uniform(0, 2 * np.pi)

        expected = simon.getStress(interior, 0.01, colat, lon, 360, step, oblq, phase, nsr)
        actual = cycloid_core.get_stress(rust_interior, 0.01, colat, lon, 360, step, oblq, phase, nsr)

        np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)


def test_get_stress_defaults_to_interior_eccentricity(interior):
    import cycloid_core
    import rust_backend

    expected = simon.getStress(interior, None, 1.1, 2.2, 360, 45, 0.01, 0.5, 0)
    actual = cycloid_core.get_stress(rust_backend.to_interior(interior), None, 1.1, 2.2, 360, 45, 0.01, 0.5, 0)

    np.testing.assert_allclose(actual, expected, rtol=1e-12)


@pytest.mark.parametrize('nsr', [0.0, 0.1])
def test_stress_field_matches_python(interior, cycloids, nsr):
    points = sample_points(cycloids)

    expected = build_field('python', interior, points, nsr)
    actual = build_field('rust', interior, points, nsr)

    assert list(actual.columns) == list(expected.columns)
    assert len(actual) == len(points) * 360
    pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-9, atol=1e-9)
    assert (actual['time'] == expected['time']).all()
    assert (actual['headingCategory'] == expected['headingCategory']).all()
    assert actual['time'].dtype == expected['time'].dtype
    assert actual['headingCategory'].dtype == expected['headingCategory'].dtype


def test_stress_field_fractional_tolerance_matches_python(interior, cycloids):
    points = sample_points(cycloids, names=('carly',), count=4)

    expected = build_field('python', interior, points, tolerance=0.5)
    actual = build_field('rust', interior, points, tolerance=0.5)

    pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-9, atol=1e-9)


def test_stress_field_ignores_frame_index(interior, cycloids):
    points = sample_points(cycloids)
    shuffled = points.sample(frac=1, random_state=5)
    shuffled.index = shuffled.index + 1000

    pd.testing.assert_frame_equal(build_field('rust', interior, shuffled), build_field('rust', interior, points))


def test_too_few_modes_raises(interior, cycloids):
    broken = copy.copy(interior)
    broken.modal_strengths = interior.modal_strengths[:1]
    broken.hv = interior.hv[:1]
    broken.lv = interior.lv[:1]

    with backend.using('rust'), pytest.raises(ValueError, match='Number of modes is disallowed'):
        tools.build_simon_stress_field(broken, sample_points(cycloids), 144.0, 0.01, 0.01, 0, is_async=False)


def test_too_few_nsr_modes_raises(interior, cycloids):
    broken = copy.copy(interior)
    broken.modal_strengths_nsr = []

    with backend.using('rust'), pytest.raises(ValueError, match='Number of NSR modes is disallowed'):
        tools.build_simon_stress_field(broken, sample_points(cycloids), 144.0, 0.01, 0.01, 0.1, is_async=False)


def test_rust_backend_does_not_call_python_field(interior, cycloids, monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError('Python reference was called under the Rust backend')

    monkeypatch.setattr(tools, 'build_simon_stress_field_py', fail)
    monkeypatch.setattr(tools, '_get_simon_stress_field_py', fail)
    points = sample_points(cycloids)

    with backend.using('rust'):
        assert len(tools.build_simon_stress_field(interior, points, 144.0, 0.01, 0.01, 0)) == len(points) * 360
        assert len(tools.get_simon_stress_field(interior, points, 144.0, 0.01, 0.01, 0)) == len(points) * 360
