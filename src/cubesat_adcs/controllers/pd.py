from __future__ import annotations

import numpy as np

from cubesat_adcs.math_utils.quaternion import multiply, conjugate, normalize
from cubesat_adcs.types import EstimatorState


def signed_vector(q_ib_hat, target_q_ib):
    """取最短弧误差的向量部，恰好半周时符号取正。"""
    qe = multiply(conjugate(normalize(target_q_ib)), normalize(q_ib_hat))
    return -qe[1:] if qe[0] < 0 else qe[1:]


class PDController:
    def __init__(self, cfg):
        c = cfg["stage5"]["pd"]
        j = np.asarray(cfg["spacecraft"]["inertia_diag_kg_m2"])
        wn, zeta = c["wn_rad_s"], c["zeta"]
        if not (0 < wn < np.inf and 0 < zeta < np.inf):
            raise ValueError("自然频率和阻尼比须为有限正数")
        self.kp = 2*j*wn**2
        self.kd = 2*j*zeta*wn

    def compute(self, est_state: EstimatorState, target_q_ib) -> np.ndarray:
        if not isinstance(est_state, EstimatorState):
            raise TypeError("控制输入必须为 EstimatorState")
        v = signed_vector(est_state.q_ib_hat, target_q_ib)
        return -self.kp*v - self.kd*est_state.omega_b_hat
