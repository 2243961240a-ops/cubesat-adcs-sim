from __future__ import annotations

import numpy as np


def dipole_axis(t, magnetic):
    """地磁偶极矩向南倾斜，随地球绕惯性系 z 轴转动。"""
    a = np.deg2rad(magnetic["tilt_deg"])
    lon = np.deg2rad(magnetic["longitude_deg"]) + magnetic["earth_rate_rad_s"] * np.asarray(t)
    return np.stack((np.sin(a)*np.cos(lon), np.sin(a)*np.sin(lon),
                     -np.cos(a)*np.ones_like(lon)), axis=-1)


def field_i(t, r_i, magnetic):
    """惯性系地磁场，输入位置单位为米，返回特斯拉。"""
    radius = np.linalg.norm(r_i, axis=-1, keepdims=True)
    if np.any(radius == 0):
        raise ValueError("偶极子中心的磁场无定义")
    n = r_i / radius
    m = magnetic["moment_a_m2"] * dipole_axis(t, magnetic)
    return magnetic["mu0_over_4pi"] * (3*np.sum(m*n, axis=-1, keepdims=True)*n - m) / radius**3
