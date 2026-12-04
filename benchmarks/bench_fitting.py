"""Times the cycloid fitting core on both backends.

Run from the repository root:

    uv run python benchmarks/bench_fitting.py                # both backends
    uv run python benchmarks/bench_fitting.py --backends rust
    uv run python benchmarks/bench_fitting.py --profile      # cProfile of one notebook-style fit on the Rust backend

The Python backend needs about a quarter of an hour for a 2000-iteration fit, so its fit is timed over
--python-iterations iterations and scaled up (the re-scoring at the end of a fit is timed once and added). Each
backend is warmed up first, so the numbers leave out numba compilation and the start of joblib's worker processes.
The Python backend caches stress fields on disk; here that cache is pointed at a temporary folder, so its
match_stresses numbers are those of a first run.
"""
import argparse
import cProfile
import os
import pstats
import sys
import tempfile
import time
import warnings
from pathlib import Path

SRC = Path(__file__).resolve().parent.parent / 'src'
sys.path.insert(0, str(SRC))
os.chdir(SRC)
warnings.filterwarnings('ignore')

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import joblib  # noqa: E402

import StressTools as tools  # noqa: E402
import backend  # noqa: E402
import cycloidData  # noqa: E402
import fitting  # noqa: E402
import utils  # noqa: E402

MIN_VALUES = np.array([0, 0.1, 0])
MAX_VALUES = np.array([360, 1, 360])
CONSTRAINTS = [
    dict(wrapValue=True, minValue=1e-8, maxValue=1),
    dict(minValue=0.62, maxValue=0.82, unstick=True),
    dict(wrapValue=True, minValue=0, maxValue=1),
]


def timed(function, repeat=1):
    """Best wall-clock time of `repeat` calls, in seconds, with the last result."""
    best = np.inf
    result = None
    for _ in range(repeat):
        start = time.perf_counter()
        result = function()
        best = min(best, time.perf_counter() - start)

    return best, result


RESCORE_COUNT = 10


def fit(curve, interior, parameter_count, iterations, rescore=True):
    start = [0.3, 0.67, 0.5][:parameter_count]

    return fitting.Adam(alpha=0.05, decay=0.05).minimize(
        fitting.test_stress_parameters, curve, start, interior, constraints=CONSTRAINTS, max_iterations=iterations,
        batch_size=16, patience=None, info_frequency=10 ** 9, rescore_count=RESCORE_COUNT,
        full_loss_function=fitting.calc_full_curve_loss if rescore else None)


def process_cycloid(curve, analysis_curve, interior, folder, iterations, parameter_count=2):
    """What the notebook's process_cycloid does for one cycloid, without the plots."""
    opt = fit(curve, interior, parameter_count, iterations)

    params = np.array(fitting.find_best_parameters(opt))
    variables = params * (MAX_VALUES[:len(params)] - MIN_VALUES[:len(params)]) + MIN_VALUES[:len(params)]
    best_fit, _ = fitting.match_stresses(analysis_curve, variables, interior, save_stress_field=True,
                                         path=os.path.join(folder, 'StressField.csv.gz'))

    columns = ['loss', 'phase', 'obliquity', 'longitude'][:parameter_count + 1]
    pd.DataFrame(opt[3], columns=columns).to_csv(os.path.join(folder, 'Fits.csv.gz'), index=False,
                                                 compression='gzip')
    best_fit.to_csv(os.path.join(folder, 'BestFit.csv.gz'), index=False, compression='gzip')

    return opt


def measure(name, interior, cycloids, high_res, iterations, python_iterations):
    rows = {}
    alex, sidon = cycloids['alex'].curve, cycloids['sidon'].curve
    repeat = 20 if name == 'rust' else 3

    with backend.using(name), tempfile.TemporaryDirectory() as folder:
        if name == 'python':
            # A first-run cache for the stress fields, instead of whatever src/cache holds
            cache = joblib.Memory(os.path.join(folder, 'cache'), verbose=0)
            tools._get_simon_stress_field_py = cache.cache(tools.build_simon_stress_field_py)

        batch = alex.sample(16, random_state=1)
        fitting.test_stress_parameters(batch, alex, np.array([0.5, 0.5]), None, None, interior)  # warm-up

        for count in (2, 3):
            params = np.array([0.4, 0.67, 0.3][:count])
            rows[f'objective call, {count} parameters'], _ = timed(
                lambda: fitting.test_stress_parameters(batch, alex, params, None, None, interior), repeat)

        full_loss = {}
        for label, curve in (('alex', alex), ('sidon', sidon)):
            full_loss[label], _ = timed(lambda: fitting.calc_full_curve_loss(curve, [0.4, 0.67], interior), repeat)
            rows[f'full-curve loss, {label} ({len(curve)} points)'] = full_loss[label]

        fit_seconds = {}
        for count in (2, 3):
            if name == 'rust':
                fit_seconds[count], opt = timed(lambda: fit(alex, interior, count, iterations))
            else:
                # Time the loop alone over a few iterations, scale it up, and add the re-scoring done once per fit
                seconds, opt = timed(lambda: fit(alex, interior, count, python_iterations, rescore=False))
                fit_seconds[count] = (seconds * iterations / len(opt[0])
                                      + (RESCORE_COUNT + 1) * full_loss['alex'])
            rows[f'{iterations}-iteration fit, alex, {count} parameters'] = fit_seconds[count]

        rows['rank 25 fits on the full curve, alex'], _ = timed(
            lambda: fitting.rank_fits_on_full_curve(opt[3], alex, interior))

        analysis = high_res['sidon'].curve
        rows[f'match_stresses, sidon ({len(analysis)} points)'], _ = timed(
            lambda: fitting.match_stresses(analysis, [140.0, 0.7], interior))
        rows[f'match_stresses + stress field file, sidon ({len(analysis)} points)'], _ = timed(
            lambda: fitting.match_stresses(analysis, [144.0, 0.7], interior, save_stress_field=True,
                                           path=os.path.join(folder, 'field.csv.gz')))

        label = f'notebook process_cycloid, alex, {iterations} iterations'
        if name == 'rust':
            rows[label], _ = timed(lambda: process_cycloid(alex, high_res['alex'].curve, interior, folder,
                                                           iterations))
        else:
            # The fit inside is short; swap its time for that of a full-length fit
            short_fit, _ = timed(lambda: fit(alex, interior, 2, python_iterations))
            seconds, _ = timed(lambda: process_cycloid(alex, high_res['alex'].curve, interior, folder,
                                                       python_iterations))
            rows[label] = seconds - short_fit + fit_seconds[2]

        rows['load all cycloids, 100 points per arc'], _ = timed(cycloidData.load_all_cycloids)
        rows['load all cycloids, 1000 points per arc'], _ = timed(
            lambda: cycloidData.load_all_cycloids(points_per_curve=1000))

    return rows


def format_seconds(seconds):
    if seconds < 1e-3:
        return f'{seconds * 1e6:.0f} µs'
    if seconds < 1:
        return f'{seconds * 1e3:.1f} ms'
    if seconds < 120:
        return f'{seconds:.2f} s'
    return f'{seconds / 60:.1f} min'


def print_table(results):
    names = list(results)
    labels = list(results[names[0]])
    header = ['measurement', *names]
    if len(names) == 2:
        header.append('speed-up')

    lines = [header]
    for label in labels:
        line = [label, *(format_seconds(results[name][label]) for name in names)]
        if len(names) == 2:
            line.append(f'{results[names[0]][label] / results[names[1]][label]:,.0f}x')
        lines.append(line)

    widths = [max(len(line[column]) for line in lines) for column in range(len(header))]
    for index, line in enumerate(lines):
        print('| ' + ' | '.join(cell.ljust(width) for cell, width in zip(line, widths)) + ' |')
        if index == 0:
            print('|' + '|'.join('-' * (width + 2) for width in widths) + '|')


def profile(interior, cycloids, high_res, iterations):
    with backend.using('rust'), tempfile.TemporaryDirectory() as folder:
        profiler = cProfile.Profile()
        profiler.enable()
        process_cycloid(cycloids['alex'].curve, high_res['alex'].curve, interior, folder, iterations)
        profiler.disable()

    pstats.Stats(profiler).sort_stats('cumulative').print_stats(30)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--backends', nargs='+', default=['python', 'rust'], choices=['python', 'rust'])
    parser.add_argument('--iterations', type=int, default=2000, help='iterations of the timed fit')
    parser.add_argument('--python-iterations', type=int, default=25,
                        help='iterations actually run on the Python backend before scaling up')
    parser.add_argument('--profile', action='store_true', help='profile one notebook-style fit on the Rust backend')
    args = parser.parse_args()

    interior = utils.import_interior('interior1')
    with backend.using('rust'):
        cycloids = cycloidData.load_all_cycloids()
        high_res = cycloidData.load_all_cycloids(points_per_curve=1000)

    if args.profile:
        profile(interior, cycloids, high_res, args.iterations)
        return

    results = {name: measure(name, interior, cycloids, high_res, args.iterations, args.python_iterations)
               for name in args.backends}
    print_table(results)


if __name__ == '__main__':
    main()
