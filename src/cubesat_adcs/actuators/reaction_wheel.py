from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from cubesat_adcs.types import ActuatorState


@dataclass(frozen=True)
class ReactionWheel:
    """三台参数相同、沿本体正主轴安装的飞轮。"""

    max_torque_n_m: float
    max_momentum_n_m_s: float
    max_speed_rpm: float
    first_order_time_const_s: float

    def target(self, body_command):
        """输入是期望施加于星体的力矩，输出为轮端限幅目标。"""
        return np.clip(-np.asarray(body_command, dtype=float),
                       -self.max_torque_n_m, self.max_torque_n_m)

    def lag_rate(self, raw, target):
        return (target - raw) / self.first_order_time_const_s

    def gate(self, momentum, raw):
        """门控依据滞后后的实际方向，反向指令需等待内部力矩过零。"""
        limit = self.max_momentum_n_m_s
        blocked = ((momentum >= limit) & (raw > 0)) | ((momentum <= -limit) & (raw < 0))
        return np.where(blocked, 0., raw)

    def output(self, momentum, raw) -> ActuatorState:
        h = np.asarray(momentum, dtype=float)
        if np.any(np.abs(h) > self.max_momentum_n_m_s):
            raise ValueError("初始轮动量超限")
        raw = np.clip(raw, -self.max_torque_n_m, self.max_torque_n_m)
        torque = self.gate(h, raw)
        speed = (h / self.max_momentum_n_m_s) * (self.max_speed_rpm * np.pi / 30)
        return ActuatorState(raw, torque, speed, torque != raw)
