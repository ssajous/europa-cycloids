"""The Rust loss, per-point errors and gradient must reproduce the Python reference."""
import copy

import numpy as np
import pytest

import backend
import fitting
import StressTools as tools

PARAMETER_SETS = [
    np.array([0.4, 0.67]),
    np.array([0.4, 0.67, 0.3]),
    np.array([0.91, 0.12]),
    np.array([0.05, 0.95, 0.77]),
]


def errors(backend_name, batch, dataset, params, interior):
    with backend.using(backend_name):
        return fitting.calc_stress_parameter_errors(batch, dataset, params, interior)


@pytest.mark.parametrize('params', PARAMETER_SETS, ids=str)
@pytest.mark.parametrize('name', ['alex', 'sidon', 'mira'])
def test_errors_match_python(interior, cycloids, name, params):
    dataset = cycloids[name].curve
    batch = dataset.sample(16, random_state=1)

    expected_loss, expected_errors = errors('python', batch, dataset, params, interior)
    actual_loss, actual_errors = errors('rust', batch, dataset, params, interior)

    assert len(expected_errors) == 16
    np.testing.assert_allclose(actual_loss, expected_loss, rtol=1e-9)
    np.testing.assert_allclose(actual_errors, expected_errors, rtol=1e-8, atol=1e-9)


@pytest.mark.parametrize('params', PARAMETER_SETS[:2], ids=str)
@pytest.mark.parametrize('name', ['alex', 'sidon', 'mira'])
def test_gradient_matches_python(interior, cycloids, name, params):
    dataset = cycloids[name].curve
    batch = dataset.sample(16, random_state=2)

    with backend.using('python'):
        expected = fitting.test_stress_parameters(batch, dataset, params, None, None, interior)
    with backend.using('rust'):
        actual = fitting.test_stress_parameters(batch, dataset, params, None, None, interior)

    np.testing.assert_allclose(actual[0], expected[0], rtol=1e-9)
    np.testing.assert_allclose(actual[1], expected[1], rtol=1e-7, atol=1e-7)
    np.testing.assert_allclose(actual[2], expected[2], rtol=1e-8, atol=1e-9)
    assert actual[1].shape == params.shape


def test_gradient_uses_the_module_gradient_step(interior, cycloids, monkeypatch):
    dataset = cycloids['alex'].curve
    batch = dataset.sample(16, random_state=2)
    params = np.array([0.4, 0.67])

    monkeypatch.setattr(fitting, 'GRADIENT_STEP', 0.05)
    with backend.using('python'):
        expected = fitting.test_stress_parameters(batch, dataset, params, None, None, interior)
    with backend.using('rust'):
        actual = fitting.test_stress_parameters(batch, dataset, params, None, None, interior)

    np.testing.assert_allclose(actual[1], expected[1], rtol=1e-7, atol=1e-7)


@pytest.mark.parametrize('name', ['alex', 'carly', 'cilicia', 'delphi', 'dirk', 'mira', 'odessa', 'sidon', 'tyrrel',
                                  'yaphet'])
def test_full_curve_loss_matches_python(interior, cycloids, name):
    dataset = cycloids[name].curve
    params = np.array([0.4, 0.67])

    with backend.using('python'):
        expected = fitting.calc_full_curve_loss(dataset, params, interior)
    with backend.using('rust'):
        actual = fitting.calc_full_curve_loss(dataset, params, interior)

    np.testing.assert_allclose(actual, expected, rtol=1e-9)


def test_unordered_rows_give_the_same_loss(interior, cycloids):
    dataset = cycloids['carly'].curve
    shuffled = dataset.sample(frac=1, random_state=9)
    shuffled.index = shuffled.index + 5000
    params = np.array([0.3, 0.5, 0.2])

    with backend.using('rust'):
        ordered_loss = fitting.calc_full_curve_loss(dataset, params, interior)
        shuffled_loss = fitting.calc_full_curve_loss(shuffled, params, interior)
        _, batch_errors = fitting.calc_stress_parameter_errors(shuffled.iloc[:16], shuffled, params, interior)
    with backend.using('python'):
        _, expected_errors = fitting.calc_stress_parameter_errors(shuffled.iloc[:16], shuffled, params, interior)

    np.testing.assert_allclose(shuffled_loss, ordered_loss, rtol=1e-12)
    np.testing.assert_allclose(batch_errors, expected_errors, rtol=1e-8, atol=1e-9)


def test_no_positive_stress_gives_nan_loss_and_zero_gradient(interior, cycloids):
    # With zero rigidity every stress is exactly zero, so no time step passes the positive-stress filter
    relaxed = copy.copy(interior)
    relaxed.rigidity = 0.0
    dataset = cycloids['alex'].curve
    batch = dataset.sample(16, random_state=1)

    with backend.using('rust'):
        loss, gradient, error_array = fitting.test_stress_parameters(batch, dataset, np.array([0.4, 0.67]), None,
                                                                     None, relaxed)

    assert np.isnan(loss)
    assert len(error_array) == 0
    np.testing.assert_array_equal(gradient, np.zeros(2))


def test_dataset_without_cusps_raises(interior, cycloids):
    dataset = cycloids['alex'].curve.copy()
    dataset['isCusp'] = False

    with backend.using('rust'), pytest.raises(ValueError, match='no cusp'):
        fitting.calc_full_curve_loss(dataset, np.array([0.4, 0.67]), interior)


def test_wrong_parameter_count_raises(interior, cycloids):
    dataset = cycloids['alex'].curve

    with backend.using('rust'), pytest.raises(ValueError, match='2 or 3 parameters'):
        fitting.calc_full_curve_loss(dataset, np.array([0.4]), interior)


def test_rust_backend_does_not_call_python_objective(interior, cycloids, monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError('Python reference was called under the Rust backend')

    monkeypatch.setattr(fitting, 'calc_stress_parameter_errors_py', fail, raising=False)
    monkeypatch.setattr(fitting, 'find_heading_error', fail)
    monkeypatch.setattr(tools, 'build_simon_stress_field', fail)
    dataset = cycloids['alex'].curve

    with backend.using('rust'):
        loss, gradient, _ = fitting.test_stress_parameters(dataset.sample(16, random_state=1), dataset,
                                                           np.array([0.4, 0.67]), None, None, interior)
        full_loss = fitting.calc_full_curve_loss(dataset, np.array([0.4, 0.67]), interior)

    assert np.isfinite(loss) and np.isfinite(full_loss) and np.isfinite(gradient).all()
