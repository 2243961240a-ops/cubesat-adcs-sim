from __future__ import annotations

import numpy as np


def _quat(q) -> np.ndarray:
    a = np.asarray(q, dtype=float)
    if a.shape != (4,) or not np.isfinite(a).all():
        raise ValueError("四元数须包含四个有限实数")
    return a


def normalize(q) -> np.ndarray:
    """先缩放再取模，避免平方溢出。"""
    a = _quat(q)
    scale = np.max(np.abs(a))
    if scale == 0:
        raise ValueError("零四元数无法归一化")
    u = a / scale
    return u / np.linalg.norm(u)


def multiply(q1, q2) -> np.ndarray:
    """标量在前的 Hamilton 积，保留输入模长的乘积。"""
    a, b = _quat(q1), _quat(q2)
    u, v = a[1:], b[1:]
    return np.r_[a[0] * b[0] - u @ v, a[0] * v + b[0] * u + np.cross(u, v)]


def conjugate(q) -> np.ndarray:
    result = _quat(q).copy()
    result[1:] *= -1
    return result


def inverse(q) -> np.ndarray:
    a = _quat(q)
    scale = np.max(np.abs(a))
    if scale == 0:
        raise ValueError("零四元数无逆")
    u = a / scale
    return conjugate(u) / (u @ u) / scale


def to_matrix(q) -> np.ndarray:
    """返回将本体系分量映射至惯性系的 R_IB。"""
    w, x, y, z = normalize(q)
    k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + 2 * (w * k + k @ k)


def from_matrix(matrix) -> np.ndarray:
    """由 R_IB 恢复 Hamilton 四元数，优先求绝对值最大分量，兼容半周旋转。"""
    r = np.asarray(matrix, dtype=float)
    tol = np.sqrt(np.finfo(float).eps)
    if (r.shape != (3, 3) or not np.all(np.isfinite(r))
            or np.max(abs(r.T @ r - np.eye(3))) > tol or np.linalg.det(r) <= 0):
        raise ValueError("输入须为三维正交旋转矩阵且行列式为正")
    trace = np.trace(r)
    # 下列矩阵等于 4 q q^T，取最大对角元对应列后归一化。
    product = np.empty((4, 4))
    product[0, 0] = 1 + trace
    product[1:, 0] = [r[2, 1]-r[1, 2], r[0, 2]-r[2, 0], r[1, 0]-r[0, 1]]
    product[0, 1:] = product[1:, 0]
    product[1:, 1:] = r + r.T + (1 - trace)*np.eye(3)
    q = normalize(product[:, np.argmax(np.diag(product))])
    return -q if q[0] < 0 else q


def exp_map(rotvec) -> np.ndarray:
    """旋转向量（弧度）映射到单位四元数，零角取连续极限。"""
    v = np.asarray(rotvec, dtype=float)
    if v.shape != (3,) or not np.isfinite(v).all():
        raise ValueError("旋转向量须包含三个有限实数")
    half = np.linalg.norm(v) / 2
    return np.r_[np.cos(half), 0.5 * np.sinc(half / np.pi) * v]


def right_error(q_true, q_hat) -> np.ndarray:
    """返回本体系右乘误差，选取标量非负的代表元。"""
    dq = multiply(conjugate(normalize(q_hat)), normalize(q_true))
    return -dq if dq[0] < 0 else dq


def error_angle(q_true, q_hat) -> float:
    dq = right_error(q_true, q_hat)
    return float(2 * np.arctan2(np.linalg.norm(dq[1:]), dq[0]))


def from_euler(roll: float, pitch: float, yaw: float) -> np.ndarray:
    """按 Rz(yaw) Ry(pitch) Rx(roll) 合成，输入单位为弧度。"""
    qx = exp_map([roll, 0, 0])
    qy = exp_map([0, pitch, 0])
    qz = exp_map([0, 0, yaw])
    return multiply(qz, multiply(qy, qx))


def to_euler(q) -> np.ndarray:
    """返回滚转、俯仰、偏航角。奇异位置固定滚转为零。"""
    r = to_matrix(q)
    c = np.hypot(r[0, 0], r[1, 0])
    pitch = np.arctan2(-r[2, 0], c)
    if c <= np.sqrt(np.finfo(float).eps):
        return np.array([0., pitch, np.arctan2(-r[0, 1], r[1, 1])])
    return np.array([np.arctan2(r[2, 1], r[2, 2]), pitch,
                     np.arctan2(r[1, 0], r[0, 0])])
