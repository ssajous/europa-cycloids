import pytest

import backend


def test_release_build():
    import cycloid_core
    assert cycloid_core.build_profile() == 'release'


def test_backend_switch():
    assert backend.get_backend() == 'rust'
    assert backend.use_rust()

    backend.set_backend('python')
    assert not backend.use_rust()

    with pytest.raises(ValueError):
        backend.set_backend('fortran')


def test_using_restores_previous_backend():
    with backend.using('python'):
        assert backend.get_backend() == 'python'
    assert backend.get_backend() == 'rust'


def test_python_reference_does_not_use_the_persistent_stress_field_cache():
    """
    joblib only notices edits to the cached function itself, so a field cached in src/cache before an edit to the
    stress equations would be served to the parity tests as the Python reference.
    """
    from pathlib import Path

    import StressTools as tools

    persistent = (Path(tools.__file__).resolve().parent / 'cache')
    location = Path(tools._get_simon_stress_field_py.store_backend.location).resolve()

    assert persistent != location and persistent not in location.parents
