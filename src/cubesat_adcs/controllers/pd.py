from __future__ import annotations

import numpy as np

from cubesat_adcs.math_utils.quaternion import multiply, conjugate, normalize
from cubesat_adcs.types import EstimatorState


def signed_vector(q_ib_hat, target_q_ib):
    """取最短弧误差的向量部，恰好半周时符号取正。"""
    qe = multiply(conjugate(normalize(target_q_ib)), normalize(q_ib_hat))
    return -qe[1:] if qe[0] < 0 else qe[1:]


def _positive_axes(value):
    """仅接受有限正标量或一维三轴参数，避免隐式广播出矩阵。"""
    a = np.asarray(value, dtype=float)
    if a.shape not in ((), (3,)) or not np.all(np.isfinite(a) & (a > 0)):
        raise ValueError("须提供有限正标量或三个有限正数")
    return np.broadcast_to(a, (3,))


def equivalent_tuning(inertia, gain):
    """从解耦反馈增益的姿态块和角速度块反求二阶参数。"""
    j = _positive_axes(inertia)
    k = np.asarray(gain, dtype=float)
    if k.shape != (3, 6):
        raise ValueError("反馈增益须为三行六列")
    theta, rate = np.hsplit(k, 2)
    for block in (theta, rate):
        if not np.allclose(block, np.diag(np.diag(block)), atol=1e-15, rtol=0):
            raise ValueError("轴间耦合增益不能等效为逐轴 PD")
    wn = np.sqrt(_positive_axes(np.diag(theta)) / j)
    return wn, _positive_axes(np.diag(rate)) / (2*j*wn)


class PDController:
    def __init__(self, cfg):
        c = cfg["stage5"]["pd"]
        j = np.asarray(cfg["spacecraft"]["inertia_diag_kg_m2"])
        wn = _positive_axes(c["wn_rad_s"])
        zeta = _positive_axes(c["zeta"])
        self.kp = 2*j*wn**2
        self.kd = 2*j*zeta*wn

    def compute(self, est_state: EstimatorState, target_q_ib) -> np.ndarray:
        if not isinstance(est_state, EstimatorState):
            raise TypeError("控制输入必须为 EstimatorState")
        v = signed_vector(est_state.q_ib_hat, target_q_ib)
        return -self.kp*v - self.kd*est_state.omega_b_hat
