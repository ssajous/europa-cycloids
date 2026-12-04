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


def test_rust_writes_the_field_file_without_pandas(interior, cycloids, tmp_path, monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError('pandas wrote the stress field under the Rust backend')

    monkeypatch.setattr(pd.DataFrame, 'to_csv', fail)
    path = tmp_path / 'field.csv.gz'

    match('rust', cycloids['alex'].curve, [144.0, 0.7], interior, save_stress_field=True, path=path)

    assert path.stat().st_size > 0


def test_saved_field_holds_the_exact_field_values(interior, cycloids, tmp_path):
    # 900 points, enough for the file to be written in several compressed blocks
    curve = cycloids['sidon'].curve
    path = tmp_path / 'field.csv.gz'

    match('rust', curve, [200.0, 0.4, 75.0], interior, save_stress_field=True, path=str(path))

    shifted = curve.copy()
    shifted['lon'] = shifted['lon'] + 75.0
    with backend.using('rust'):
        expected = tools.build_simon_stress_field(interior, shifted, phase_degrees=200.0, eccentricity=0.01,
                                                  obliquity_radians=np.radians(0.4), nsr_radians=0, steps=360)
    # The default float parser of read_csv can be one unit in the last place off
    actual = pd.read_csv(path, float_precision='round_trip')

    assert len(actual) == len(curve) * 360
    pd.testing.assert_frame_equal(actual[list(expected.columns)], expected, check_exact=True)

    overall_max = expected['stress'].to_numpy().reshape(-1, 360).max(axis=1).repeat(360)
    np.testing.assert_array_equal(actual['overallMaxStress'], overall_max)
    np.testing.assert_array_equal(actual['stressPctOfMax'], expected['stress'].to_numpy() / overall_max)


def test_saved_field_is_readable_as_plain_gzip_text(interior, cycloids, tmp_path):
    import gzip

    curve = cycloids['sidon'].curve
    path = tmp_path / 'field.csv.gz'
    match('rust', curve, [144.0, 0.7], interior, save_stress_field=True, path=str(path))

    with gzip.open(path, 'rt') as file:
        lines = file.read().splitlines()

    assert lines[0] == 'lon,lat,stress,heading,headingCategory,deltaStress,time,overallMaxStress,stressPctOfMax'
    assert len(lines) == len(curve) * 360 + 1
    assert all(line.count(',') == 8 for line in lines)
    # Whole-number columns are written as integers
    assert all(field.lstrip('-').isdigit() for line in lines[1:400] for field in (line.split(',')[4],
                                                                                 line.split(',')[6]))


@pytest.mark.parametrize('backend_name', ['python', 'rust'])
def test_saving_into_a_missing_folder_raises(interior, cycloids, tmp_path, backend_name):
    path = tmp_path / 'missing' / 'field.csv.gz'

    with pytest.raises(OSError):
        match(backend_name, cycloids['alex'].curve.iloc[::25], [144.0, 0.7], interior, save_stress_field=True,
              path=str(path))
