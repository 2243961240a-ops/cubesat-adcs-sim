from __future__ import annotations

# 数据契约分别声明真值与估计状态，后续控制接口仅使用估计状态。

from dataclasses import dataclass
from typing import Optional

import numpy as np


@dataclass
class TrueState:
    """动力学传播维护的卫星真实物理状态（严禁直接传入控制器）。"""

    t: float
    q_ib: np.ndarray  # shape (4,)，标量在前 Hamilton 单位四元数 [qw, qx, qy, qz]
    omega_b: np.ndarray  # shape (3,)，本体系角速度 [rad/s]
    h_w: np.ndarray  # shape (3,)，三轴反作用轮角动量 [N*m*s]


@dataclass
class SensorMeasurement:
    """传感器在某采样时刻的输出数据包。"""

    t: float
    omega_m: Optional[np.ndarray] = None  # shape (3,)，陀螺测量角速度 [rad/s]
    mag_b: Optional[np.ndarray] = None  # shape (3,)，本体系磁强计测量矢量 [T] 或归一化矢量
    sun_b: Optional[np.ndarray] = None  # shape (3,)，本体系太阳单位矢量（地影期为 None）
    sun_valid: bool = False  # 地影判据输出：True 表示处于光照期且太敏有效


@dataclass
class EstimatorState:
    """姿态确定模块输出的估计状态（控制器唯一允许使用的状态输入）。"""

    t: float
    q_ib_hat: np.ndarray  # shape (4,)，估计姿态四元数 [qw, qx, qy, qz]
    omega_b_hat: np.ndarray  # shape (3,)，扣除估计零偏后的角速度 [rad/s]
    bias_g_hat: np.ndarray  # shape (3,)，估计陀螺零偏 [rad/s]
    cov: np.ndarray  # shape (6, 6)，误差状态 [delta_theta; delta_bias_g] 协方差矩阵


@dataclass
class ActuatorState:
    """三轴反作用轮执行器内部状态与输出。"""

    tau_w_raw: np.ndarray  # shape (3,)，一阶滞后环节内部力矩状态 [N*m]
    tau_w_actual: np.ndarray  # shape (3,)，实际施加于飞轮转子的力矩 [N*m]
    omega_w_rad_s: np.ndarray  # shape (3,)，三轴飞轮转速 [rad/s]
    saturated: np.ndarray  # shape (3,)，dtype=bool，各轴当前是否处于饱和截断状态
