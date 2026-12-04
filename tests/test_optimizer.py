"""The Rust Adam loop and fit ranking must reproduce the Python reference."""
import re
from unittest import mock

import numpy as np
import pandas as pd
import pytest

import backend
import fitting

ITERATIONS = 60
BATCH_SIZE = 16

CONSTRAINTS = [
    dict(minValue=0, maxValue=1, wrapValue=True),
    dict(minValue=0, maxValue=1),
    dict(minValue=0, maxValue=1, wrapValue=True),
]


def draw_batches(dataset, iterations, seed):
    rng = np.random.RandomState(seed)
    return np.array([rng.choice(len(dataset), BATCH_SIZE, replace=False) for _ in range(iterations)])


def minimize(backend_name, dataset, interior, start=(0.4, 0.67), objective=None, **options):
    settings = dict(constraints=CONSTRAINTS, batch_size=BATCH_SIZE, max_iterations=ITERATIONS, patience=None,
                    info_frequency=10_000, full_loss_function=fitting.calc_full_curve_loss)
    settings.update(options)

    with backend.using(backend_name):
        return fitting.Adam(alpha=0.05, decay=0.05).minimize(objective or fitting.test_stress_parameters, dataset,
                                                             list(start), interior, **settings)


def replay_in_python(history, dataset, interior, redrawn=None, draws=None, **options):
    """
    Runs the Python loop along a trajectory that is already known: at each iteration the Python objective is
    evaluated at the parameters `history` has for that iteration, and the loop applies its own Adam update to the
    result. The loop's parameters then reproduce the trajectory only if every update, constraint and stopping
    decision agrees with the one that produced `history`.

    Two free-running loops are not compared on every curve because a fit amplifies rounding differences (roughly a
    hundred times per iteration on some curves), which says nothing about whether the two loops implement the same
    steps.

    `redrawn` is `(parameter index, minimum, maximum)` of a parameter with an `unstick` constraint. The two loops
    redraw such a parameter with different random number generators, so when the Python loop redraws it is handed
    the value the trajectory has next. The trajectory is then reproduced only if the Python loop redraws at the
    iterations where the trajectory did: a redraw it misses leaves its own value in place, and one the trajectory
    lacks would need a value outside the range, which the caller checks for. Every value handed out is appended to
    `draws`, so that the caller can also check that the Python loop only redraws when it has left the range.
    """
    evaluated = 0

    def objective(batch, full_dataset, params, param_diff, previous_error, interior_structure):
        nonlocal evaluated
        evaluated += 1
        return fitting.test_stress_parameters_py(batch, full_dataset, history[evaluated - 1][1:], param_diff,
                                                 previous_error, interior_structure)

    def next_value_in_trajectory():
        index, low, high = redrawn
        # After the last iteration the redrawn value is not part of the trajectory any more
        value = history[evaluated][1 + index] if evaluated < len(history) else low
        if draws is not None:
            draws.append(value)
        return (value - low) / (high - low)

    with mock.patch.object(np.random, 'rand', next_value_in_trajectory if redrawn else np.random.rand):
        result = minimize('python', dataset, interior, objective=objective, **options)
    assert evaluated == len(history), 'the Python loop stopped before the end of the trajectory'

    return result


def assert_same_fit(actual, expected, rtol=1e-7):
    losses, best_case, final_case, history = actual
    expected_losses, expected_best, expected_final, expected_history = expected

    assert history.shape == expected_history.shape
    np.testing.assert_allclose(history, expected_history, rtol=rtol)
    np.testing.assert_allclose(losses, expected_losses, rtol=rtol)

    assert set(best_case) == set(expected_best)
    for key in expected_best:
        np.testing.assert_allclose(best_case[key], expected_best[key], rtol=rtol)

    assert set(final_case) == {'loss', 'parameters'}
    np.testing.assert_allclose(final_case['loss'], expected_final['loss'], rtol=rtol)
    np.testing.assert_allclose(final_case['parameters'], expected_final['parameters'], rtol=rtol)


@pytest.fixture(scope='session')
def alex(cycloids):
    return cycloids['alex'].curve


@pytest.fixture(scope='session')
def alex_batches(alex):
    return draw_batches(alex, ITERATIONS, seed=3)


@pytest.fixture(scope='session')
def rust_fit(alex, alex_batches, interior):
    return minimize('rust', alex, interior, batch_indices=alex_batches)


def test_every_step_matches_python(alex, alex_batches, interior, rust_fit):
    expected = replay_in_python(rust_fit[3], alex, interior, batch_indices=alex_batches)

    assert len(rust_fit[0]) == ITERATIONS
    assert rust_fit[3].shape == (ITERATIONS, 3)
    assert set(rust_fit[1]) == {'loss', 'parameters', 'batchLoss'}
    assert_same_fit(rust_fit, expected)


def test_every_step_with_longitude_matches_python(cycloids, interior):
    dataset = cycloids['sidon'].curve
    options = dict(start=(0.2, 0.5, 0.9), max_iterations=25, batch_indices=draw_batches(dataset, 25, seed=11),
                   full_loss_function=None)

    actual = minimize('rust', dataset, interior, **options)
    expected = replay_in_python(actual[3], dataset, interior, **options)

    assert actual[3].shape == (25, 4)
    assert set(actual[1]) == {'loss', 'parameters'}
    # The longitude wraps around both ends of its range during this fit
    assert np.ptp(actual[3][:, 3]) > 0.9
    assert_same_fit(actual, expected)


def test_a_free_running_fit_matches_python(alex, alex_batches, interior, rust_fit):
    # On this curve the two loops stay together for the whole run; see replay_in_python for why that is not a given
    losses, _, final_case, history = minimize('python', alex, interior, batch_indices=alex_batches,
                                              full_loss_function=None)

    assert history.shape == (ITERATIONS, 3)
    np.testing.assert_allclose(rust_fit[3], history, rtol=1e-6)
    np.testing.assert_allclose(rust_fit[0], losses, rtol=1e-6)
    np.testing.assert_allclose(rust_fit[2]['loss'], final_case['loss'], rtol=1e-6)
    np.testing.assert_allclose(rust_fit[2]['parameters'], final_case['parameters'], rtol=1e-6)


def test_rust_loop_does_not_call_python(alex, interior, monkeypatch):
    import rust_backend

    def fail(*args, **kwargs):
        raise AssertionError('Python code was called from the Rust optimizer loop')

    monkeypatch.setattr(rust_backend, 'test_stress_parameters', fail)
    monkeypatch.setattr(rust_backend, 'calc_stress_parameter_errors', fail)
    monkeypatch.setattr(fitting, 'test_stress_parameters_py', fail)
    monkeypatch.setattr(fitting.Adam, '_minimize_py', fail, raising=False)
    monkeypatch.setattr(pd.DataFrame, 'sample', fail)

    losses, best_case, final_case, history = minimize('rust', alex, interior, max_iterations=10, seed=1)

    assert len(losses) == 10
    assert np.isfinite(best_case['loss'])


def test_seed_makes_a_run_reproducible(alex, interior):
    first = minimize('rust', alex, interior, max_iterations=30, seed=7)
    second = minimize('rust', alex, interior, max_iterations=30, seed=7)
    other = minimize('rust', alex, interior, max_iterations=30, seed=8)

    np.testing.assert_array_equal(first[3], second[3])
    assert first[1]['loss'] == second[1]['loss']
    assert not np.array_equal(first[3], other[3])


def test_without_a_seed_runs_follow_numpy_random_state(alex, interior):
    np.random.seed(5)
    first = minimize('rust', alex, interior, max_iterations=20)
    np.random.seed(5)
    second = minimize('rust', alex, interior, max_iterations=20)
    third = minimize('rust', alex, interior, max_iterations=20)

    np.testing.assert_array_equal(first[3], second[3])
    assert not np.array_equal(first[3], third[3])


def test_seed_is_honoured_by_the_python_loop(alex, interior):
    first = minimize('python', alex, interior, max_iterations=3, seed=7, full_loss_function=None)
    second = minimize('python', alex, interior, max_iterations=3, seed=7, full_loss_function=None)

    np.testing.assert_array_equal(first[3], second[3])


def test_batches_are_drawn_without_replacement_from_the_whole_curve(alex, interior):
    # With a batch the size of the curve every iteration sees every point, so the batch loss is the full loss
    losses, best_case, _, history = minimize('rust', alex, interior, batch_size=len(alex), max_iterations=3, seed=2)

    with backend.using('rust'):
        expected = [fitting.calc_full_curve_loss(alex, row[1:], interior) for row in history]

    np.testing.assert_allclose(losses, expected, rtol=1e-9)


@pytest.mark.parametrize('backend_name', ['python', 'rust'])
def test_batch_larger_than_curve_raises(alex, interior, backend_name):
    with pytest.raises(ValueError, match='larger sample than population'):
        minimize(backend_name, alex, interior, batch_size=10_000, max_iterations=2)


def test_batch_indices_out_of_range_raise(alex, interior):
    batches = np.full((5, BATCH_SIZE), len(alex))
    with pytest.raises(ValueError, match='batch_indices'):
        minimize('rust', alex, interior, max_iterations=5, batch_indices=batches)


def test_too_few_batch_indices_raise(alex, alex_batches, interior):
    with pytest.raises(ValueError, match='batch_indices'):
        minimize('rust', alex, interior, max_iterations=20, batch_indices=alex_batches[:5])


def test_custom_objective_uses_the_python_loop(alex, interior):
    calls = []

    def counting_objective(*args):
        calls.append(1)
        return fitting.test_stress_parameters(*args)

    losses, _, _, history = minimize('rust', alex, interior, objective=counting_objective, max_iterations=4,
                                     full_loss_function=None)

    assert len(calls) == 4
    assert history.shape == (4, 3)


def test_custom_full_loss_function_uses_the_python_loop(alex, interior):
    calls = []

    def counting_full_loss(dataset, params, interior_structure):
        calls.append(1)
        return fitting.calc_full_curve_loss(dataset, params, interior_structure)

    _, best_case, _, _ = minimize('rust', alex, interior, max_iterations=4, full_loss_function=counting_full_loss,
                                  rescore_count=2)

    assert len(calls) == 3
    assert 'batchLoss' in best_case


def test_patience_stops_the_loop_early(alex, interior):
    losses, _, _, history = minimize('rust', alex, interior, max_iterations=500, patience=5, loss_window=5,
                                     min_improvement=0.5, seed=4)

    assert 10 <= len(losses) < 500
    assert len(history) == len(losses)


def test_patience_stops_at_the_same_iteration_as_python(alex, alex_batches, interior):
    options = dict(batch_indices=alex_batches, patience=3, loss_window=4, min_improvement=0.2,
                   full_loss_function=None)

    actual = minimize('rust', alex, interior, **options)
    expected = replay_in_python(actual[3], alex, interior, **options)

    assert len(actual[0]) < ITERATIONS
    assert_same_fit(actual, expected)


def test_threshold_stops_the_loop(alex, interior):
    losses, _, final_case, _ = minimize('rust', alex, interior, threshold=50, max_iterations=40, seed=4)

    assert len(losses) < 40
    assert final_case['loss'] <= 50
    assert np.all(losses[:-1] > 50)


def test_threshold_stops_at_the_same_iteration_as_python(alex, alex_batches, interior, rust_fit):
    # A threshold that the fit first gets under about a third of the way through
    threshold = np.min(rust_fit[0][:20]) + 1e-6
    stop = int(np.argmax(rust_fit[0] <= threshold)) + 1
    assert 5 < stop <= 20
    options = dict(threshold=threshold, batch_indices=alex_batches, full_loss_function=None)

    actual = minimize('rust', alex, interior, **options)
    expected = replay_in_python(actual[3], alex, interior, **options)

    assert len(actual[0]) == stop
    assert actual[2]['loss'] <= threshold
    assert_same_fit(actual, expected)


@pytest.mark.parametrize('backend_name', ['python', 'rust'])
def test_unstick_constraint_keeps_parameters_inside_their_range(alex, interior, backend_name):
    constraints = [dict(minValue=0.39, maxValue=0.41, unstick=True), dict(minValue=0.6, maxValue=0.7)]

    _, best_case, final_case, history = minimize(backend_name, alex, interior, constraints=constraints,
                                                 max_iterations=12, seed=9, full_loss_function=None)

    assert np.all((history[:, 1] >= 0.39) & (history[:, 1] <= 0.41))
    assert np.all((history[:, 2] >= 0.6) & (history[:, 2] <= 0.7))
    # The phase moves 0.05 on the first step, so it must have been redrawn inside the range at least once
    assert len(np.unique(history[:, 1])) > 2


def test_unstick_redraws_at_the_same_iterations_as_python(alex, alex_batches, interior, monkeypatch):
    low, high = 0.36, 0.44
    constraints = [dict(minValue=low, maxValue=high, unstick=True), dict(minValue=0.6, maxValue=0.7)]
    options = dict(constraints=constraints, max_iterations=30, batch_indices=alex_batches[:30],
                   full_loss_function=None)

    actual = minimize('rust', alex, interior, **options)
    history = actual[3]
    assert np.all((history[:, 1] >= low) & (history[:, 1] <= high))

    # Where the phase stood when the Python loop applied the constraints: outside the range means a redraw
    adjust_parameters = fitting.Adam.adjust_parameters
    stepped_to = []

    def recording_adjust_parameters(params, limits):
        stepped_to.append(params[0])
        return adjust_parameters(params, limits)

    monkeypatch.setattr(fitting.Adam, 'adjust_parameters', staticmethod(recording_adjust_parameters))
    draws = []
    expected = replay_in_python(history, alex, interior, redrawn=(0, low, high), draws=draws, **options)

    # The fit leaves the range at both ends, and also takes steps that stay inside it
    stepped_to = np.array(stepped_to)
    assert np.sum(stepped_to > high) >= 1 and np.sum(stepped_to < low) >= 2
    assert np.sum((stepped_to >= low) & (stepped_to <= high)) >= 5
    assert len(draws) == np.sum((stepped_to > high) | (stepped_to < low))
    assert_same_fit(actual, expected)


def test_missing_constraint_raises_like_python(alex, interior):
    with pytest.raises(IndexError):
        minimize('rust', alex, interior, constraints=[{}], max_iterations=2, seed=1)


@pytest.mark.parametrize('options', [dict(info_frequency=20), dict(verbose=True)], ids=['frequency', 'verbose'])
def test_progress_lines_match_python(alex, alex_batches, interior, capsys, options):
    options = dict(options, batch_indices=alex_batches[:40], max_iterations=40, full_loss_function=None)

    capsys.readouterr()
    fit = minimize('rust', alex, interior, **options)
    actual = capsys.readouterr().out.splitlines()
    replay_in_python(fit[3], alex, interior, **options)
    expected = capsys.readouterr().out.splitlines()

    number = re.compile(r'-?\d+\.\d+(?:e-?\d+)?')
    assert len(expected) == (80 if options.get('verbose') else 4)
    assert [number.sub('#', line) for line in actual] == [number.sub('#', line) for line in expected]
    np.testing.assert_allclose([float(value) for line in actual for value in number.findall(line)],
                               [float(value) for line in expected for value in number.findall(line)], rtol=1e-6)


def rank(backend_name, history, dataset, interior, **options):
    with backend.using(backend_name):
        return fitting.rank_fits_on_full_curve(history, dataset, interior, **options)


@pytest.mark.parametrize('options', [dict(candidates=8), dict(candidates=5, min_separation=0.05)], ids=str)
def test_rank_fits_matches_python(alex, interior, rust_fit, options):
    history = rust_fit[3]

    expected = rank('python', history, alex, interior, **options)
    actual = rank('rust', history, alex, interior, **options)

    assert actual.shape == expected.shape
    np.testing.assert_allclose(actual, expected, rtol=1e-8)


def test_rank_fits_accepts_a_frame_and_skips_nan_losses(alex, interior, rust_fit):
    history = rust_fit[3].copy()
    history[np.argmin(history[:, 0]), 0] = np.nan
    frame = pd.DataFrame(history, columns=['loss', 'phase', 'obliquity'])

    expected = rank('python', frame, alex, interior, candidates=6)
    actual = rank('rust', frame, alex, interior, candidates=6)

    np.testing.assert_allclose(actual, expected, rtol=1e-8)


def test_rank_fits_does_not_call_python(alex, interior, rust_fit, monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError('Python scoring was called under the Rust backend')

    monkeypatch.setattr(fitting, 'calc_full_curve_loss', fail)
    monkeypatch.setattr(fitting, 'rank_fits_on_full_curve_py', fail, raising=False)

    ranked = rank('rust', rust_fit[3], alex, interior, candidates=4)

    assert ranked.shape == (4, 3)
    assert np.all(np.diff(ranked[:, 0]) >= 0)


def test_rank_fits_with_no_usable_rows_is_empty(alex, interior):
    history = np.array([[np.nan, 0.4, 0.6], [np.nan, 0.5, 0.6]])

    ranked = rank('rust', history, alex, interior)

    assert ranked.shape == (0, 3)


@pytest.mark.parametrize('options', [
    dict(rescore_count=None),
    dict(rescore_count=None, full_loss_function=None),
    dict(loss_window=None, patience=None),
], ids=str)
def test_none_arguments_the_python_loop_accepts_still_work(alex, interior, options):
    # rescore_count=None re-scores every iteration and loss_window is never read without patience
    expected = minimize('python', alex, interior, max_iterations=2, seed=1, **options)
    actual = minimize('rust', alex, interior, max_iterations=2, seed=1, **options)

    assert len(actual[0]) == len(expected[0]) == 2
    assert set(actual[1]) == set(expected[1])


def test_default_seed_draw_does_not_depend_on_the_platform_integer_size(alex, interior, monkeypatch):
    # With numpy 1.x on Windows the default integer is 32 bits and randint rejects larger bounds
    randint = np.random.randint

    def randint_with_32_bit_default(low, high=None, size=None, dtype=None):
        if dtype is None:
            if max(low, high or 0) > 2 ** 31 - 1:
                raise ValueError('high is out of bounds for int32')
            return randint(low, high, size)
        return randint(low, high, size, dtype=dtype)

    monkeypatch.setattr(np.random, 'randint', randint_with_32_bit_default)

    losses, _, _, _ = minimize('rust', alex, interior, max_iterations=3)

    assert len(losses) == 3
