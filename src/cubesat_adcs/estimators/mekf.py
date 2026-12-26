from __future__ import annotations

import numpy as np
from scipy.linalg import expm

from cubesat_adcs.math_utils.quaternion import exp_map, multiply, normalize, right_error, to_matrix
from cubesat_adcs.types import EstimatorState


def skew(v):
    x, y, z = v
    return np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])


def symmetric(a):
    return (a + a.T) / 2


def right_jacobian(a):
    """右乘重置雅可比，微小转角用泰勒展开避免相消。"""
    theta = np.linalg.norm(a)
    k = skew(a)
    if theta < np.finfo(float).eps**0.25:
        return np.eye(3) - k/2 + k@k/6
    return (np.eye(3) - (1-np.cos(theta))/theta**2*k
            + (theta-np.sin(theta))/theta**3*(k@k))


def attitude_error(truth, estimate):
    """取右乘误差的主旋转向量，单位 rad。"""
    dq = right_error(truth, estimate)
    s = np.linalg.norm(dq[1:])
    return dq[1:] * (2*np.arctan2(s, dq[0])/s if s else 2.)


def discretize(omega, dt, sigma_v, sigma_u):
    """冻结角速率，用 Van Loan 分块指数积分连续白噪声。"""
    f = np.zeros((6, 6))
    f[:3, :3] = -skew(omega)
    f[:3, 3:] = -np.eye(3)
    g = np.diag([-1.]*3 + [1.]*3)
    qc = np.diag([sigma_v**2]*3 + [sigma_u**2]*3)
    block = np.zeros((12, 12))
    block[:6, :6] = f
    block[:6, 6:] = g @ qc @ g.T
    block[6:, 6:] = -f.T
    result = expm(dt * block)
    phi = result[:6, :6]
    return phi, symmetric(result[:6, 6:] @ phi.T)


def observation_jacobian(predicted):
    return np.column_stack((skew(predicted), np.zeros((3, 3))))


def unit(v):
    a = np.asarray(v, dtype=float)
    length = np.linalg.norm(a)
    if a.shape != (3,) or not np.isfinite(length) or length == 0:
        raise ValueError("观测与参考须为有限非零三维矢量")
    return a / length


class MEKF:
    """六维局部误差，名义状态为本体到惯性系四元数与陀螺零偏。"""

    def __init__(self, q0, cfg):
        init, sensors = cfg["mekf"], cfg["sensors"]
        gyro = sensors["gyro"]
        self.dt = gyro["dt_s"]
        self.sigma_v = np.deg2rad(gyro["arw_deg_sqrt_hr"]) / 60
        self.sigma_u = gyro["rrw_rad_s_3_2"]
        self.sun_std = np.deg2rad(sensors["sun_sensor"]["sigma_deg"])
        self.mag_std = np.deg2rad(sensors["magnetometer"]["sigma_deg"])
        self.q = normalize(q0)
        self.bias = np.deg2rad(init["initial_bias_deg_s"])
        std = np.deg2rad(init["attitude_std_deg"] + init["bias_std_deg_s"])
        if std.shape != (6,) or not np.all(np.isfinite(std) & (std > 0)):
            raise ValueError("初始误差标准差须为六个有限正数")
        self.p = np.diag(std**2)
        self.ticks = 0
        self.last_rate = self.bias.copy()

    def predict(self, omega_m):
        self.last_rate = np.asarray(omega_m, dtype=float).copy()
        rate = self.last_rate - self.bias
        self.q = normalize(multiply(self.q, exp_map(rate * self.dt)))
        phi, qd = discretize(rate, self.dt, self.sigma_v, self.sigma_u)
        self.p = symmetric(phi @ self.p @ phi.T + qd)
        self.ticks += 1

    def update_vector(self, reference_i, measured_b, sigma):
        if measured_b is None:
            return
        predicted = to_matrix(self.q).T @ unit(reference_i)
        residual = unit(measured_b) - predicted
        h = observation_jacobian(predicted)
        noise = np.eye(3) * sigma**2
        ph = self.p @ h.T
        gain = np.linalg.solve(h @ ph + noise, ph.T).T
        delta = gain @ residual
        left = np.eye(6) - gain @ h
        pc = left @ self.p @ left.T + gain @ noise @ gain.T
        # 注入后不保留局部均值，只将后验协方差搬到新的切空间。
        a = delta[:3]
        self.q = normalize(multiply(self.q, exp_map(a)))
        self.bias += delta[3:]
        reset = np.eye(6)
        reset[:3, :3] = right_jacobian(a)
        self.p = symmetric(reset @ pc @ reset.T)

    def update(self, sun_i, sun_b, mag_i, mag_b):
        self.update_vector(sun_i, sun_b, self.sun_std)
        self.update_vector(mag_i, mag_b, self.mag_std)

    def state(self) -> EstimatorState:
        return EstimatorState(self.ticks*self.dt, self.q.copy(), self.last_rate-self.bias,
                              self.bias.copy(), self.p.copy())
