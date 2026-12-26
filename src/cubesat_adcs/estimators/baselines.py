from __future__ import annotations

import numpy as np

from cubesat_adcs.estimators.triad import triad
from cubesat_adcs.math_utils.quaternion import exp_map, multiply, normalize


class GyroOnly:
    """仅接受初始 TRIAD 姿态和后续未经补偿的陀螺读数。"""

    def __init__(self, q0, dt):
        if q0 is None:
            raise ValueError("纯陀螺基线要求首拍 TRIAD 有效")
        self.q = normalize(q0)
        self.dt = dt

    def predict(self, omega_m):
        self.q = normalize(multiply(self.q, exp_map(np.asarray(omega_m)*self.dt)))
        return self.q.copy()


def static_triad(sun_i, sun_b, mag_i, mag_b, min_angle_deg):
    """逐拍求解，不缓存上一拍，缺测和共线均返回 None。"""
    return triad(sun_i, mag_i, sun_b, mag_b, min_angle_deg)
