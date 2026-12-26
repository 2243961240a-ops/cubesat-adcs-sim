from __future__ import annotations

import numpy as np

from cubesat_adcs.math_utils.quaternion import from_matrix


def _unit(v):
    if v is None:
        return None
    a = np.asarray(v, dtype=float)
    if a.shape != (3,) or not np.all(np.isfinite(a)):
        return None
    scale = np.max(np.abs(a))
    if scale == 0:
        return None
    a = a / scale
    return a / np.linalg.norm(a)


def _frame(sun, magnetic, threshold):
    u, v = _unit(sun), _unit(magnetic)
    if u is None or v is None:
        return None
    cross = np.cross(u, v)
    sine = np.linalg.norm(cross)
    if sine < threshold:
        return None
    w = cross / sine
    return np.column_stack((u, w, np.cross(u, w)))


def triad(sun_i, magnetic_i, sun_b, magnetic_b, min_angle_deg) -> np.ndarray | None:
    """太阳为主矢量，任一坐标系观测退化时返回 None。"""
    if not 0 < min_angle_deg < 90:
        raise ValueError("共线阈值须在 0 和 90 度之间")
    if sun_b is None:
        return None
    threshold = np.sin(np.deg2rad(min_angle_deg))
    inertial = _frame(sun_i, magnetic_i, threshold)
    body = _frame(sun_b, magnetic_b, threshold)
    if inertial is None or body is None:
        return None
    return from_matrix(inertial @ body.T)
