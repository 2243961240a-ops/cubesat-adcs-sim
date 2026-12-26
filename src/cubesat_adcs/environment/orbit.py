from __future__ import annotations

import numpy as np


def period_s(orbit):
    radius = orbit["earth_radius_m"] + orbit["altitude_m"]
    return 2 * np.pi * np.sqrt(radius**3 / orbit["mu_m3_s2"])


def position_i(t, orbit):
    """圆轨道位置，时间可为标量或一维数组，末轴为惯性系三分量。"""
    inc, node, phase = np.deg2rad([orbit["inclination_deg"], orbit["raan_deg"],
                                   orbit["initial_phase_deg"]])
    u = phase + 2 * np.pi * np.asarray(t) / period_s(orbit)
    p = np.array([np.cos(node), np.sin(node), 0.])
    q = np.array([-np.sin(node)*np.cos(inc), np.cos(node)*np.cos(inc), np.sin(inc)])
    radius = orbit["earth_radius_m"] + orbit["altitude_m"]
    return radius * (np.cos(u)[..., None]*p + np.sin(u)[..., None]*q)


def sun_valid(r_i, orbit):
    """背阳侧且位于圆柱内部才判为地影，切点仍可见。"""
    s = np.asarray(orbit["sun_i"])
    along = np.asarray(r_i) @ s
    distance = np.linalg.norm(r_i - along[..., None] * s, axis=-1)
    valid = ~((along < 0) & (distance < orbit["earth_radius_m"]))
    return bool(valid) if valid.ndim == 0 else valid
