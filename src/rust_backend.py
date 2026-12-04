"""Bridge between the notebooks' pandas objects and the Rust extension module `cycloid_core`.

This is the only module that imports `cycloid_core`. Each function here has the same inputs and outputs as the Python
function it stands in for; `fitting` and `StressTools` call these when `backend.use_rust()` is true.
"""
import numpy as np
import pandas as pd

import cycloid_core


def _floats(values):
    return [float(value) for value in values]


def _optional_float(value):
    return None if value is None else float(value)


def to_interior(interior) -> 'cycloid_core.Interior':
    """Converts a `utils.Interior` into the Rust interior structure."""
    return cycloid_core.Interior(
        viscosity=float(interior.viscosity),
        rigidity=float(interior.rigidity),
        surface_gravity=float(interior.surface_gravity),
        radius=float(interior.radius),
        eccentricity=float(interior.eccentricity),
        he=float(interior.he),
        le=float(interior.le),
        modal_strengths=_floats(interior.modal_strengths),
        hv=_floats(interior.hv),
        lv=_floats(interior.lv),
        he_nsr=_optional_float(interior.he_NSR),
        le_nsr=_optional_float(interior.le_NSR),
        modal_strengths_nsr=_floats(interior.modal_strengths_nsr),
        hv_nsr=_floats(interior.hv_NSR),
        lv_nsr=_floats(interior.lv_NSR),
    )


def _column(frame: pd.DataFrame, name: str, dtype=np.float64) -> np.ndarray:
    return np.ascontiguousarray(frame[name].to_numpy(), dtype=dtype)


def _is_integer(value) -> bool:
    return isinstance(value, (int, np.integer)) and not isinstance(value, bool)


def build_simon_stress_field(interior, point_frame, phase_degrees, eccentricity, obliquity_radians, nsr_radians,
                             tolerance=1, steps=360) -> pd.DataFrame:
    """Rust version of `StressTools.build_simon_stress_field`."""
    columns = cycloid_core.stress_field(
        to_interior(interior),
        _column(point_frame, 'lon'),
        _column(point_frame, 'lat'),
        float(phase_degrees),
        float(eccentricity),
        float(obliquity_radians),
        float(nsr_radians),
        tolerance=float(tolerance),
        steps=int(steps))

    field = pd.DataFrame(columns)
    if _is_integer(tolerance):
        # An integer tolerance gives integer heading categories in the Python version
        field['headingCategory'] = field['headingCategory'].astype(np.int64)

    return field


def create_cycloid_bezier(arcs, points_per_curve=100, max_error=0.05) -> pd.DataFrame:
    """Rust version of `fitting.create_cycloid_bezier`."""
    arc_points = [np.ascontiguousarray(np.array(arc), dtype=np.float64) for arc in arcs]
    columns = cycloid_core.create_cycloid_bezier(arc_points, int(points_per_curve), float(max_error))

    curve = pd.DataFrame(columns)
    curve['headingCategory'] = curve['headingCategory'].astype(np.int64)

    return curve
