from __future__ import annotations

from pathlib import Path
from decimal import Decimal

import numpy as np
import yaml


def validate_inertia(body: dict) -> None:
    """按十进制配置值检查严格边界，避免浮点误差放行恰好 10% 的偏差。"""
    mass = body["mass_kg"]
    x, y, z = body["dimensions_m"]
    if not all(np.isfinite(a) and a > 0 for a in (mass, x, y, z)):
        raise ValueError("质量和尺寸必须为有限正数")
    inertia = np.asarray(body["inertia_diag_kg_m2"], dtype=float)
    if inertia.shape != (3,) or not np.all(np.isfinite(inertia) & (inertia > 0)):
        raise ValueError("对角惯量须为三个有限正数")
    moments = [Decimal(str(i)) for i in inertia]
    if 2 * max(moments) >= sum(moments):
        raise ValueError("主惯量不满足严格三角不等式")
    m, a, b, c = (Decimal(str(v)) for v in (mass, x, y, z))
    for moment, pair in zip(moments, (b*b+c*c, a*a+c*c, a*a+b*b)):
        if 10 * abs(12 * moment - m * pair) >= m * pair:
            raise ValueError("标称主惯量相对均匀基准的偏差必须小于 10%")


def load_config(path: str | Path) -> dict:
    with Path(path).open(encoding="utf-8") as stream:
        cfg = yaml.safe_load(stream)
    validate_inertia(cfg["spacecraft"])
    for key in ("max_torque_n_m", "max_momentum_n_m_s", "max_speed_rpm",
                "first_order_time_const_s"):
        value = cfg["reaction_wheel"][key]
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"飞轮参数 {key} 必须为有限正数")
    dt = cfg["simulation"]["dt_sim_s"]
    if not np.isfinite(dt) or dt <= 0:
        raise ValueError("仿真步长须为有限正数")
    for name, sensor in cfg["sensors"].items():
        ratio = sensor["dt_s"] / dt
        if not np.isfinite(ratio) or ratio < 1 or not np.isclose(ratio, round(ratio), rtol=0):
            raise ValueError(f"{name} 采样间隔须为仿真步长的正整数倍")
        for key in ("arw_deg_sqrt_hr", "rrw_rad_s_3_2", "sigma_deg"):
            if key in sensor and not (0 <= sensor[key] < np.inf):
                raise ValueError(f"{name} 噪声强度须为有限非负数")
    orbit = cfg["orbit"]
    for key in ("earth_radius_m", "altitude_m", "mu_m3_s2"):
        if not 0 < orbit[key] < np.inf:
            raise ValueError(f"{key} 须为有限正数")
    sun = np.asarray(orbit["sun_i"])
    if sun.shape != (3,) or not np.isclose(np.linalg.norm(sun), 1., rtol=0):
        raise ValueError("惯性系太阳方向须为三维单位矢量")
    if not 0 < cfg["triad"]["min_angle_deg"] < 90:
        raise ValueError("共线阈值须在 0 和 90 度之间")
    return cfg
