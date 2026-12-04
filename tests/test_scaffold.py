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
