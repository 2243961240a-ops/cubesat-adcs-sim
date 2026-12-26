from __future__ import annotations

import numpy as np

from cubesat_adcs.actuators.reaction_wheel import ReactionWheel
from cubesat_adcs.math_utils.integrators import rk4_step
from cubesat_adcs.math_utils.quaternion import multiply, normalize
from cubesat_adcs.types import ActuatorState, TrueState


def quaternion_rate(q_ib, omega_b):
    """本体系角速度对应右乘纯四元数。"""
    return 0.5 * multiply(q_ib, np.r_[0., omega_b])


def angular_acceleration(inertia_diag, omega_b, h_w, tau_w, tau_d):
    """保留原参数名，同时接受主惯量向量和本体系完整惯量张量。"""
    j = np.asarray(inertia_diag)
    total_b = (j * omega_b if j.ndim == 1 else j @ omega_b) + h_w
    torque = -np.cross(omega_b, total_b) - tau_w + tau_d
    return torque / j if j.ndim == 1 else np.linalg.solve(j, torque)


def propagate(state: TrueState, dt: float, inertia_diag, *, tau_d=None,
              wheel: ReactionWheel | None = None, body_command=None,
              raw=None) -> tuple[TrueState, ActuatorState | None]:
    """步内指令及本体系外力矩保持常值。下一步传入上一步的 tau_w_raw。"""
    if not np.isfinite(dt) or dt <= 0:
        raise ValueError("步长须为有限正数")
    j = np.asarray(inertia_diag, dtype=float)
    zero = np.zeros(3)
    external = zero if tau_d is None else np.asarray(tau_d, dtype=float)
    raw = zero if raw is None else raw
    if wheel is None and (body_command is not None or np.any(raw)):
        raise ValueError("力矩指令或滞后状态需要飞轮模型")
    if wheel is not None:
        raw = wheel.output(state.h_w, raw).tau_w_raw
        target = wheel.target(zero if body_command is None else body_command)
    y = np.concatenate((state.q_ib, state.omega_b, state.h_w, raw))
    # 限制滞后环节的积分步长，抑制粗采样下的数值振荡。
    count = 1 if wheel is None else int(np.ceil(dt / wheel.first_order_time_const_s))
    step = dt / count

    def rhs(t, x):
        q, omega, h, lag = x[:4], x[4:7], x[7:10], x[10:]
        if wheel is None:
            torque = lag_dot = zero
        else:
            torque = wheel.gate(h, lag)
            lag_dot = wheel.lag_rate(lag, target)
        accel = angular_acceleration(j, omega, h, torque, external)
        return np.concatenate((quaternion_rate(q, omega), accel, torque, lag_dot))

    for i in range(count):
        y = rk4_step(rhs, state.t + i * step, y, step)
        y[:4] = normalize(y[:4])
        if wheel is not None:
            # 跨步触限时撤回超额冲量的反作用，保持 Jω+h 不变。
            limit = wheel.max_momentum_n_m_s
            bounded = np.clip(y[7:10], -limit, limit)
            excess = y[7:10] - bounded
            if j.ndim == 1:
                y[4:7] += excess / j
            elif np.any(excess):
                y[4:7] += np.linalg.solve(j, excess)
            y[7:10] = bounded
    updated = TrueState(state.t + dt, y[:4], y[4:7], y[7:10])
    output = None if wheel is None else wheel.output(updated.h_w, y[10:])
    return updated, output
