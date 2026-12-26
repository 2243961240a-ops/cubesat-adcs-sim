from __future__ import annotations

import numpy as np
from scipy.linalg import solve_continuous_are

from cubesat_adcs.types import EstimatorState
from .pd import signed_vector


def design(inertia, q_diag, r_diag):
    """返回 CARE 增益、完整闭环矩阵与各轴频率，便于比较整定前后。"""
    j = np.asarray(inertia, dtype=float)
    if not all(np.all(np.isfinite(v) & (np.asarray(v) > 0)) for v in (j, q_diag, r_diag)):
        raise ValueError("主惯量和对角权重须为有限正数")
    a = np.zeros((6, 6))
    a[:3, 3:] = np.eye(3)
    b = np.vstack((np.zeros((3, 3)), np.diag(1/j)))
    q, r = np.diag(q_diag), np.diag(r_diag)
    p = solve_continuous_are(a, b, q, r)
    gain = np.linalg.solve(r, b.T @ p)
    closed = a - b @ gain
    poles = np.linalg.eigvals(closed)
    pairs = np.array([np.linalg.eigvals(closed[np.ix_([i, i+3], [i, i+3])])
                      for i in range(3)])
    natural = np.sqrt(abs(np.prod(pairs, axis=1)))
    return gain, closed, poles, pairs, natural


class LQRController:
    def __init__(self, cfg):
        c = cfg["stage5"]["lqr"]
        j = cfg["spacecraft"]["inertia_diag_kg_m2"]
        self.k, self.closed, self.poles, self.pairs, self.natural = design(
            j, c["q_diag"], c["r_diag"])
        bandwidth = 1 / cfg["reaction_wheel"]["first_order_time_const_s"]
        limit = min(c["pole_limit_rad_s"], bandwidth)
        if (np.any(self.poles.real >= 0) or np.max(abs(self.poles)) >= limit
                or self.natural.max() >= limit):
            raise ValueError("闭环不稳定或超过飞轮带宽校核门限")

    def compute(self, est_state: EstimatorState, target_q_ib) -> np.ndarray:
        if not isinstance(est_state, EstimatorState):
            raise TypeError("控制输入必须为 EstimatorState")
        v = signed_vector(est_state.q_ib_hat, target_q_ib)
        return -self.k @ np.concatenate((2*v, est_state.omega_b_hat))
