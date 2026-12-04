"""Selects which implementation runs the numerical core: the Rust extension (default) or the Python reference.

Set the EUROPA_BACKEND environment variable to 'python' or 'rust' before importing, or call set_backend() at any time.
"""
import os
from contextlib import contextmanager

BACKENDS = ('rust', 'python')

_backend = 'rust'


def set_backend(name: str) -> None:
    global _backend

    name = str(name).lower()
    if name not in BACKENDS:
        raise ValueError(f"Unknown backend '{name}'. Expected one of {BACKENDS}")

    _backend = name


def get_backend() -> str:
    return _backend


def use_rust() -> bool:
    return _backend == 'rust'


@contextmanager
def using(name: str):
    """Temporarily switches backend, e.g. `with backend.using('python'): ...`"""
    previous = get_backend()
    set_backend(name)
    try:
        yield
    finally:
        set_backend(previous)


set_backend(os.environ.get('EUROPA_BACKEND', 'rust'))
