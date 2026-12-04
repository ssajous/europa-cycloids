"""Shared pytest setup.

The modules in src/ use flat imports and paths relative to the working directory, so the tests run with src/ on
sys.path and as the current directory.
"""
import os
import sys
import warnings
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parent.parent / 'src'
sys.path.insert(0, str(SRC))
os.chdir(SRC)

warnings.filterwarnings('ignore', category=DeprecationWarning)
warnings.filterwarnings('ignore', category=FutureWarning)

import backend  # noqa: E402


@pytest.fixture(autouse=True)
def _restore_backend():
    previous = backend.get_backend()
    yield
    backend.set_backend(previous)


@pytest.fixture(scope='session')
def interior():
    import utils
    return utils.import_interior('interior1')


@pytest.fixture(scope='session')
def cycloids():
    """All cycloids at 100 points per arc, built with the Python reference implementation."""
    import cycloidData
    with backend.using('python'):
        return cycloidData.load_all_cycloids()
